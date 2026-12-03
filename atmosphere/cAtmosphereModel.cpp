#include <cstdio>
#include <string>
#include <map>
/*
 * Atmosphere General Circulation Modell(AGCM) applied to laminar flow
 * program for the computation of geo-atmospherical circulating flows in a spherical shell
 * including the magnetic field of the Earth
 * finite difference scheme for the solution of the 3D Navier-Stokes equations
 * with 1 additional transport equations to describe the salinity
 * 4th order Runge-Kutta scheme to solve 2nd order differential equations inside an inner iterational loop
 * Poisson equation for the pressure solution in an outer iterational loop
 * temperature distribution given as a parabolic distribution from pole to pole, zonaly constant
 * code developed by Roger Grundmann, Zum Marktsteig 1, D-01728 Bannewitz(roger.grundmann@web.de)
*/


#include "cAtmosphereModel.h"

#include <cstdlib>   // getenv/atof for the ATM_RADIAL_SHAPIRO_STRENGTH A/B knob

#include "MoistConvection.h"

#include "ZeroCatIceScheme.h"
#include "OneCatIceScheme.h"
#include "TwoCatIceScheme.h"
#include "ThreeCatIceScheme.h"
#include "SaturationAdjustment.h"
#include "ConvectiveAdjustment.h"
#include "IceSchemeCommon.h"
#include "VelocityInitializer.h"
#include "PressureSolverAtm.h"
#include "ThermoAtm.h"
#include "UtilsAtm.h"
#include "BC_Atm.h"
#include "TurbulenceAtm.h"
#include "MultiLayerRadiation.h"

// ATM_T_DAMP_GROUND (default 1; 0 restores the old call, byte-identical; 2026-11-27, user: "apply fix 1 to all
// three and measure it"). The 1-2-1 de-checkerboard of t (set-up and moist block) ran along i from the
// fluid floor, and with the clamped floor its update at the ground row is T0 += (T1 - T0)/4: every call
// pulled the ground a quarter of the way to the first air layer. The ground row is not an air cell -- it
// carries the surface energy balance of MultiLayerRadiation, and densities() hangs the whole column and
// the surface pressure from it -- so on ATHAD_PERID (12 bar, dry adiabat ~5 K across the first layer)
// it cost -1.30 K pole / -1.36 K equator per moist step against +0.07 / +0.36 K the radiative blend gave
// back (ATM_SFC_DIAG + a stage probe, scratch only): the ground and with it the column fell 4.5 K per
// 100 iterations. With 1 the horizontal passes are unchanged (ground row included) and the vertical pass
// starts one row higher, so level i_topography+1 is the clamped floor and the ground is not touched.
// Same k, j, i order as the single call.
// ATM_T_DAMP_GROUND = 2 (DEFAULT since 2026-11-29): the ground row is out of the horizontal passes as well -- they get
// the same first-air-row floor as the vertical one, and damp_wiggles skips rows below its floor, so every air row is
// filtered exactly as before and the ground row is not touched at all. Measured with ATM_GROUND_PROBE (100 it, the
// coupled ground): the horizontal passes were the last writer of the ground row besides its own balance -- ATHAD
// -0.14 K, ATHAD_PERID -0.025 K, ATHAD_COND -0.028 K. =1 is the 2026-11-28 branch (vertical pass only), =0 the original.
static void damp_wiggles_t(Array& t, const std::vector<std::vector<int>>& i_topography)
{
    static const int mode = [](){ const char* e = getenv("ATM_T_DAMP_GROUND"); return e ? atoi(e) : 2; }();
    if (mode == 0) { AtomUtils::damp_wiggles(t, &i_topography, true, true, true); return; }
    std::vector<std::vector<int>> i_air(i_topography);
    for (auto& row : i_air) for (auto& v : row) v += 1;
    AtomUtils::damp_wiggles(t, (mode >= 2) ? &i_air : &i_topography, false, true, true);
    AtomUtils::damp_wiggles(t, &i_air, true, false, false);
}

// ATM_C_DAMP_GROUND (DEFAULT 1: the ground row keeps its water; =0 restores the old single call; ported from ATHAD_PERID 792e490 /
// b9a3d8a, register row PERID-FIRST-LAYER; use it only together with ATM_MOIST_CLOUDY and ATM_SAT_KEEP_GROUND: alone it is worse
// than off, measured in ATHAD_PERID). The smoothing of c (set-up and moist block) pulls the ground row a quarter of the way to
// level 1, c(0) = (3 c0 + c1) / 4, which puts the saturated air over the sea just under the 0.99 that densities() needs for its
// moist branch, so the first layer turns dry. With 1 the call is made as before and the ground row is put back afterwards: every
// air row gets exactly the same filter from the same input.
static void damp_wiggles_c(Array& c, const std::vector<std::vector<int>>& i_topography)
{
    static const bool keep = [](){ const char* e = getenv("ATM_C_DAMP_GROUND"); return !e || atoi(e) != 0; }();
    if (!keep) { AtomUtils::damp_wiggles(c, &i_topography, true, true, true); return; }
    std::vector<double> ground((size_t)c.jm * c.km);
    for (int j = 0; j < c.jm; j++)
        for (int k = 0; k < c.km; k++) ground[(size_t)j * c.km + k] = c.x[i_topography[j][k]][j][k];
    AtomUtils::damp_wiggles(c, &i_topography, true, true, true);
    for (int j = 0; j < c.jm; j++)
        for (int k = 0; k < c.km; k++) c.x[i_topography[j][k]][j][k] = ground[(size_t)j * c.km + k];
}

// ATM_MOIST_SMOOTH=<0|1|2> (default 0; register row HAD-RK-BASE; ported 2026-12-03 from ATHAD_PERID 80d6fb7, 998025d, 965a2f6, 965ab8e, a41a5f5; the measurements quoted are ATHAD_PERID's) -- THE SMOOTHING OF c, cloud AND ice (set-up and moist block).
// 0: damp_wiggles in k, j and i, and damp_wiggles_c for c: 1-2-1 in the level number, with no layer masses. Measured
//    (ATM_MOIST_BUDGET): it adds +0.022 % of the water per call, the difference of larger errors, because the ground row of c is
//    put back while the air keeps what it took from it; its vertical pass also puts cloud into the ground row.
// 1 (B): the horizontal passes as before; the vertical pass in flux form on the air rows only. Between two rows
//    F = 0.25 min(M_i, M_i+1) (q_i+1 - q_i), M = the row's air mass (dp), and M_i q_i changes by the difference of its two F:
//    the column's water does not change, and as no row gives more than half of itself (min), q >= 0 stays. With equal
//    masses it is the 1-2-1 filter.
// 2 (C): the horizontal passes only.
// In 1 and 2 the ground row of all three fields is put back, so nothing is exchanged with it, and the MERIDIONAL pass is in
// flux form too (2026-12-01, after ATM_RK_MOIST_BASE made its loss of 0.0024 % of the water per call real): between two
// latitude rows F = 0.25 min(W_j, W_j+1) (q_j+1 - q_j), W = cos(lat) dp, air rows only. A level's sum of W q does not
// change and q >= 0 stays; the pole rows have W = 0 and take no part. The zonal pass is unchanged. Temperature is not touched.
// ATM_C_NO_MERID=1 (default 0 = off; modes 1 and 2 only): no meridional pass for VAPOUR (cloud and ice keep theirs, the zonal pass
// stays). The pass moves vapour to the colder poles, where it condenses; with ATM_RK_MOIST_BASE=1 that cloud stays (pair P0 / P1).
// ATM_CLOUD_NO_MERID=1 (default 0 = off; modes 1 and 2 only): the same for the CLOUD WATER (ice keeps its pass).
// ATM_ICE_NO_MERID=1 (default 0 = off; modes 1 and 2 only): the same for the ICE. Its pass feeds the cloud spike at 58 N / S.
static int moistSmoothMode()
{
    static const int v = [](){ const char* e = getenv("ATM_MOIST_SMOOTH"); const int n = e ? atoi(e) : 0; return (n == 1 || n == 2) ? n : 0; }();
    return v;
}
static void dampMoist(Array& q, const Array& p_stat, const std::vector<std::vector<int>>& i_topography, bool is_c, const char* name)
{
    const int mode = moistSmoothMode();
    if (mode == 0) {
        if (is_c) damp_wiggles_c(q, i_topography);
        else      AtomUtils::damp_wiggles(q, &i_topography, true, true, true);
        return;
    }
    const int im = q.im, jm = q.jm, km = q.km;
    std::vector<double> ground((size_t)jm * km);
    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++) ground[(size_t)j * km + k] = q.x[i_topography[j][k]][j][k];
    static const bool check = [](){ const char* e = getenv("ATM_MOIST_BUDGET"); return e && atoi(e) != 0; }();
    // The check's sums run over 2.6 million cells: in double their own rounding reached 1.1e-12 of the total (2026-12-01), as large as
    // the limit of the test. They are long double now; the plain double sums are printed beside them. Print-only.
    long double before = 0.0L, after = 0.0L;
    double before_d = 0.0, after_d = 0.0, q_min = 0.0;
    AtomUtils::damp_wiggles(q, &i_topography, false, false, true);       // zonal
    static const bool no_merid_c = [](){ const char* e = getenv("ATM_C_NO_MERID"); const bool on = e && atoi(e) != 0;
        if (on) printf("      ATM_C_NO_MERID=1: no meridional smoothing of the vapour\n");
        return on; }();
    static const bool no_merid_cloud = [](){ const char* e = getenv("ATM_CLOUD_NO_MERID"); const bool on = e && atoi(e) != 0;
        if (on) printf("      ATM_CLOUD_NO_MERID=1: no meridional smoothing of the cloud water\n");
        return on; }();
    static const bool no_merid_ice = [](){ const char* e = getenv("ATM_ICE_NO_MERID"); const bool on = e && atoi(e) != 0;
        if (on) printf("      ATM_ICE_NO_MERID=1: no meridional smoothing of the ice\n");
        return on; }();
    const bool merid = !(is_c && no_merid_c) && !(no_merid_cloud && std::string(name) == "cloud")
                                             && !(no_merid_ice   && std::string(name) == "ice");
    if (merid) {
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:before,after,before_d,after_d) reduction(min:q_min)
    for (int i = 1; i < im; i++) {                                      // meridional, flux form
        for (int k = 0; k < km; k++) {
            auto weight = [&](int j) {
                if (j <= 0 || j >= jm - 1 || i <= i_topography[j][k]) return 0.0;   // the poles have no area; air rows only
                const double d = (i < im - 1) ? p_stat.x[i][j][k] - p_stat.x[i+1][j][k] : p_stat.x[i][j][k];
                return (d > 0.0) ? d * std::cos((j / (double)(jm - 1) - 0.5) * M_PI) : 0.0; };
            double F_before = 0.0, q_j = q.x[i][0][k], W_j = weight(0);
            for (int j = 0; j < jm; j++) {
                const double q_next = (j < jm - 1) ? q.x[i][j+1][k] : 0.0;
                const double W_next = (j < jm - 1) ? weight(j + 1)  : 0.0;
                const double F = 0.25 * std::min(W_j, W_next) * (q_next - q_j);
                const double q_new = (W_j > 0.0) ? q_j + (F - F_before) / W_j : q_j;
                q.x[i][j][k] = q_new;
                if (check) { before += (long double)W_j * q_j; after += (long double)W_j * q_new; before_d += W_j * q_j; after_d += W_j * q_new;
                             q_min = std::min(q_min, q_new); }
                F_before = F; q_j = q_next; W_j = W_next;
            }
        }
    }
    }
    if (check && merid)
        printf("      [moist flux] %-5s meridional pass: sum(dp cos q) %.10Le -> %.10Le, relative change %+.2Le, lowest value %+.2e (plain double sums: %+.2e)\n",
               name, before, after, (before > 0.0L) ? after / before - 1.0L : 0.0L, q_min, (before_d > 0.0) ? after_d / before_d - 1.0 : 0.0);
    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++) q.x[i_topography[j][k]][j][k] = ground[(size_t)j * km + k];
    if (mode != 1) return;

    before = after = 0.0L; before_d = after_d = q_min = 0.0;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:before,after,before_d,after_d) reduction(min:q_min)
    for (int j = 0; j < jm; j++) {
        for (int k = 0; k < km; k++) {
            const int i0 = i_topography[j][k] + 1;                      // the first air row
            auto mass = [&](int i) {                                    // dp, as in waterBudget(); a top row without one takes no part
                const double d = (i < im - 1) ? p_stat.x[i][j][k] - p_stat.x[i+1][j][k] : p_stat.x[i][j][k];
                return (d > 0.0) ? d : 0.0; };
            double F_below = 0.0, q_i = q.x[i0][j][k], M_i = mass(i0);
            for (int i = i0; i < im; i++) {
                const double q_up = (i < im - 1) ? q.x[i+1][j][k] : 0.0;
                const double M_up = (i < im - 1) ? mass(i + 1)     : 0.0;
                const double F = (i < im - 1) ? 0.25 * std::min(M_i, M_up) * (q_up - q_i) : 0.0;
                const double q_new = (M_i > 0.0) ? q_i + (F - F_below) / M_i : q_i;
                q.x[i][j][k] = q_new;
                if (check) { before += (long double)M_i * q_i; after += (long double)M_i * q_new; before_d += M_i * q_i; after_d += M_i * q_new;
                             q_min = std::min(q_min, q_new); }
                F_below = F; q_i = q_up; M_i = M_up;
            }
        }
    }
    if (check)
        printf("      [moist flux] %-5s vertical pass: sum(dp q) %.10Le -> %.10Le, relative change %+.2Le, lowest value %+.2e (plain double sums: %+.2e)\n",
               name, before, after, (before > 0.0L) ? after / before - 1.0L : 0.0L, q_min, (before_d > 0.0) ? after_d / before_d - 1.0 : 0.0);
}


using namespace std;
using namespace tinyxml2;
using namespace AtomUtils;


extern std::vector<std::vector<double> > m_node_weights;


cAtmosphereModel* cAtmosphereModel::m_model = NULL;

const double cAtmosphereModel::pi180 = 180.0/M_PI;                      // pi180 = 57.3

const double cAtmosphereModel::the_degree = 1.0;                        // compares to 1° step size laterally
const double cAtmosphereModel::phi_degree = 1.0;                        // compares to 1° step size longitudinally

// The radial step must span exactly 1.0 over the im levels, so that rad.z runs 1.0 .. 2.0
// and metricShellLength() reads one rad.z unit as the shell thickness.
//
// This was a hard-coded 0.025, silently tied to im = 41 (0.025 x 40 = 1.0). The two
// constants were independent and consistent only by coincidence: raising im to 61 left
// dr at 0.025, so rad.z ran 1.0 .. 2.5, one rad.z unit was read as 932 km instead of
// 300 km, and the domain top landed at 1399 km with the whole column clamped to t_00.
// Deriving it from im removes the coupling.
const double cAtmosphereModel::dr = 1.0/(double)(cAtmosphereModel::im - 1);

const double cAtmosphereModel::dthe = the_degree/pi180; 
const double cAtmosphereModel::dphi = phi_degree/pi180;
    
const double cAtmosphereModel::the0 = 0.0;                              // North Pole
const double cAtmosphereModel::phi0 = 0.0;                              // zero meridian in Greenwich

//earth's radius is r_earth = 6731 km, here it is assumed to be infinity, circumference of the earth 40074 km 
const double cAtmosphereModel::r0 = 1.0;                                // non-dimensional
//const double cAtmosphereModel::r_Earth = 6731.001;                      // in km

const double cAtmosphereModel::residuum_ref_atm = 1.0e-2;               // criterium to finish global iterations




cAtmosphereModel::cAtmosphereModel():
    i_topography(std::vector<std::vector<int> >(jm, std::vector<int>(km, 0))),
    i_tropopause(std::vector<std::vector<int> >(jm, std::vector<int>(km, 0))),
    i_landscape(std::vector<std::vector<int> >(jm, std::vector<int>(km, 0))),

    has_printed_welcome_msg(false){

    // If Ctrl-C is pressed, quit
    signal(SIGINT, exit);

    // set default configuration
    SetDefaultConfig();

    m_model = this;

    //  Coordinate system in form of a spherical shell
    //  rad for r-direction normal to the surface of the earth, the for lateral and phi for longitudinal direction
    rad.initArray_1D(im, 0);                                            // radial coordinate direction
    the.initArray_1D(jm, 0);                                            // lateral coordinate direction
    phi.initArray_1D(km, 0);                                            // longitudinal coordinate direction
}

cAtmosphereModel::~cAtmosphereModel(){
    m_model = NULL;
    logger().close();
}
 
#include "cAtmosphereDefaults.cpp.inc"

/*
*
*/
// ATM_ICE_CENSUS=1. Free function so it can be called at MORE THAN ONE POINT in the
// moist sequence, because where it is sampled decides what it means: the ice scheme
// reads c and q_Ice immediately after SaturationAdjustment, so a census taken after
// the ice scheme AND MoistConvection measures a different state than the gates saw.
// ==================== WHICH CONVECTION SCHEME RUNS (2026-10-10) ====================
// ATM_CONV_SCHEME=<adjust|tiedtke>. DEFAULT `adjust` SINCE 2026-10-10, AT THE USER'S INSTRUCTION
// ("replace the Tiedtke scheme with a simple moist convective adjustment"); `tiedtke` restores
// the mass-flux scheme (MoistConvection.h) and with it every number recorded before that date.
//
// WHAT `adjust` IS IN THIS TREE. A moist convective adjustment holds a column on the moist
// adiabat where it is saturated and on the dry one where it is not, and lets the condensate
// that results rain out. Both halves already run here every moist step, unconditionally:
//   - ThermoAtm::densities() rebuilds t from the surface up with SaturationH2O::moistLapse
//     (invariant 4): the lapse rate is the saturated adiabat wherever condensation is possible
//     and g/cp elsewhere. That is the HARD limit of an adjustment -- there is no superadiabatic
//     layer left for a separate routine to find, and one called before densities() would be
//     overwritten by it.
//   - SaturationAdjustment condenses what exceeds saturation, with its latent heat, and the
//     ice scheme turns the condensate into precipitation.
// So `adjust` adds no routine: it stops calling the mass-flux scheme, and zeroes the four
// tendencies that scheme feeds the right-hand sides (MC_t, MC_q, MC_v, MC_w), its precipitation
// P_conv, and its updraft / downdraft fields, so that nothing stale is read or written out.
//
// WHY THE MASS-FLUX SCHEME GOES (README, 2026-10-10): it is ATOM_Precipitation's Tiedtke scheme
// with Earth constants on a 60 bar column. Measured here: its updraft condensate is annihilated
// by detraining the environment's cloud, so it forms no rain; with that repaired its
// sub-iteration cycles with period 2; made consistent it forms 2.3e7 mm/a of rain and
// re-evaporates all of it; and through all of that the large-scale state moves in the 7th digit.
//
// WHAT IS LOST WITH IT, knowingly: convective transport of moisture (MC_q) and of momentum
// (MC_v, MC_w), and MC_t -- which densities() discarded anyway. A convective adjustment that
// also MIXES moisture and momentum over the adjusted depth is the natural next step if the
// measurements ask for it; it is not written.
static bool convTiedtke(){
    static const bool v = [](){
        const char* e = getenv("ATM_CONV_SCHEME");
        return e && std::string(e) == "tiedtke"; }();
    return v;
}

static void convectionStep(cAtmosphereModel& m, int iter_n)
{
    if(convTiedtke()){
        MoistConvection(m).run(iter_n);                                // rainfall from convecting clouds
        return;
    }
    static bool announced = false;
    if(!announced){
        announced = true;
        std::cout << std::endl
                  << "      AGCM: convection scheme = moist convective adjustment: the moist adiabat of"
                     " densities() + SaturationAdjustment; the Tiedtke mass-flux scheme is not called"
                     " (ATM_CONV_SCHEME=tiedtke restores it)" << std::endl;
    }
    Array* const fields[] = { &m.MC_t, &m.MC_q, &m.MC_v, &m.MC_w, &m.P_conv,
                              &m.M_u, &m.M_d, &m.E_u, &m.D_u, &m.E_d, &m.D_d,
                              &m.q_v_u, &m.q_c_u, &m.q_v_d,
                              &m.c_u, &m.g_p, &m.e_d, &m.e_l, &m.e_p,
                              &m.u_u, &m.u_d, &m.v_u, &m.v_d, &m.w_u, &m.w_d };
    for(Array* f : fields){
        #pragma omp parallel for collapse(2) schedule(static)
        for(int i = 0; i < m.im; i++)
            for(int j = 0; j < m.jm; j++)
                for(int k = 0; k < m.km; k++)
                    f->x[i][j][k] = 0.0;
    }
}

static void iceCensusFn(cAtmosphereModel& m, const char* where)
{
// ATM_ICE_CENSUS=1 — IS THE ICE BRANCH DEAD, AND IF SO WHY?
//
// COND's diagnostics show cloud ice and snow existing at 63 km while max S_i is
// 0.0 and min S_i is -1.0, i.e. ice is only ever DESTROYED — no production term
// fires. The ice production gates are t_nuc = 267.15 K, t_d = 248.15 K,
// t_hn = 236.15 K and t_r_frz = 271.15 K.
//
// I CALLED THOSE "ABSOLUTE EARTH TEMPERATURES", AND THAT NEEDS TESTING RATHER
// THAN ASSERTING. They are properties of WATER, not of Earth: water freezes near
// 273 K and supercooled droplets nucleate homogeneously near -37 C whatever
// planet they are on, and the pressure correction is negligible here (ice Ih's
// Clapeyron slope gives -0.44 K at 60 bar). So the gates may be perfectly
// correct, and the branch may be dead for a PHYSICAL reason: COND is a 513 K sea
// under 60 bar, where the saturation temperature is ~549 K, so its clouds
// condense hundreds of kelvin ABOVE freezing and legitimately cannot glaciate.
//
// The two readings are distinguishable by one question: IS THERE CLOUD WATER IN
// COLD AIR? If cloud water exists below 273 K and the ice terms still do not
// fire, the gates or their guards are at fault. If cloud water only ever exists
// in air far too warm, the gates are right and there is nothing to repair —
// COND is simply a warm-rain planet.
//
// Print-only, default off; reads fields and writes none.
{
    static const bool ice_census = [](){
        const char* e = getenv("ATM_ICE_CENSUS"); return e && atoi(e) != 0; }();
    if(ice_census){
        constexpr double q_thr = 1.0e-6;       // kg/kg, "cloud is present"
        double T_cw_min = 1.0e30, T_cw_max = 0.0;
        double T_ci_min = 1.0e30, T_ci_max = 0.0;
        long long n_cw = 0, n_cw_sub273 = 0, n_cw_sub236 = 0;
        long long n_ci = 0, n_cold = 0, n_cells = 0;
        // ATHAD item 74 follow-up: condensate sitting where IceSchemeCommon::canCondense
        // says no condensed phase can exist (supercritical, or superheated with p_sat > p).
        // The ice scheme evaporates exactly these, so counting them at each stage says WHICH
        // routine puts them there — the attribution item 74 left unmeasured.
        long long n_forbid = 0, n_forbid_crit = 0;
        double q_forbid = 0.0;
        #pragma omp parallel for collapse(2) schedule(static) \
                reduction(min:T_cw_min,T_ci_min) reduction(max:T_cw_max,T_ci_max) \
                reduction(+:n_cw,n_cw_sub273,n_cw_sub236,n_ci,n_cold,n_cells,n_forbid,n_forbid_crit,q_forbid)
        for(int i = 0; i < m.im; i++){
            for(int j = 0; j < m.jm; j++){
                for(int k = 0; k < m.km; k++){
                    const double T  = m.t.x[i][j][k] * m.t_0;
                    const double cw = m.cloud.x[i][j][k];
                    const double ci = m.ice.x[i][j][k];
                    n_cells++;
                    if(T < 273.15) n_cold++;
                    if(cw > q_thr){
                        n_cw++;
                        T_cw_min = std::min(T_cw_min, T);
                        T_cw_max = std::max(T_cw_max, T);
                        if(T < 273.15) n_cw_sub273++;
                        if(T < 236.15) n_cw_sub236++;
                    }
                    if(ci > q_thr){
                        n_ci++;
                        T_ci_min = std::min(T_ci_min, T);
                        T_ci_max = std::max(T_ci_max, T);
                    }
                    const double q_cond = std::max(0.0, cw) + std::max(0.0, ci)
                                        + std::max(0.0, m.gr.x[i][j][k]);
                    if(q_cond > q_thr && !IceSchemeCommon::canCondense(m, T, i, j, k)){
                        n_forbid++;
                        q_forbid += q_cond;
                        if(T >= AtmMixture::T_CRIT_H2O) n_forbid_crit++;
                    }
                }
            }
        }
        cout << "      AGCM: ice census [" << where << "] — cells " << n_cells
             << ",  T < 273.15 K in " << n_cold << endl;
        {   // Sample a few offending cells with every quantity the two predicates use,
            // because two derivations from the source have already been wrong about why.
            int shown = 0;
            for(int i = 0; i < m.im && shown < 3; i++)
              for(int j = 0; j < m.jm && shown < 3; j++)
                for(int k = 0; k < m.km && shown < 3; k++){
                    const double T = m.t.x[i][j][k] * m.t_0;
                    const double q_cond = std::max(0.0, m.cloud.x[i][j][k])
                                        + std::max(0.0, m.ice.x[i][j][k])
                                        + std::max(0.0, m.gr.x[i][j][k]);
                    if(q_cond <= q_thr || IceSchemeCommon::canCondense(m, T, i, j, k)) continue;
                    const double M_other = AtmMixture::M_nonwater(m.c.x[i][j][k],
                                              m.co2.x[i][j][k], m.m_comp.M_bg);
                    const double p_l   = m.p_stat.x[i][j][k];
                    const double E_liq = SaturationH2O::saturationPressure(T);
                    const double E_aut = SaturationH2O::saturationPressureAuto(T);
                    printf("            forbid sample [%d][%d][%d]  T=%.2f K  p=%.4g hPa"
                           "  E_liq=%.4g  E_auto=%.4g  qsat_liq=%.6f  qsat_auto=%.6f"
                           "  q_v=%.6f  q_cond=%.6g\n",
                           i, j, k, T, p_l, E_liq, E_aut,
                           SaturationH2O::saturationMassFraction(E_liq, p_l, M_other),
                           SaturationH2O::saturationMassFraction(E_aut, p_l, M_other),
                           m.c.x[i][j][k], q_cond);
                    shown++;
                }
        }
        cout << "            CONDENSATE WHERE canCondense IS FALSE: " << n_forbid
             << " cells (" << n_forbid_crit << " supercritical, "
             << (n_forbid - n_forbid_crit) << " superheated),  total q = "
             << q_forbid << " kg/kg" << endl;
        cout << "            cloud water in " << n_cw << " cells, T range "
             << std::fixed << std::setprecision(1)
             << (n_cw ? T_cw_min : 0.0) << " .. " << (n_cw ? T_cw_max : 0.0)
             << " K;  of these " << n_cw_sub273 << " below 273.15 and "
             << n_cw_sub236 << " below 236.15" << endl;
        cout << "            cloud ice   in " << n_ci << " cells, T range "
             << (n_ci ? T_ci_min : 0.0) << " .. " << (n_ci ? T_ci_max : 0.0)
             << " K" << std::defaultfloat << endl;

        // CAN S_i_dep FIRE AT ALL? It is the only ice source left once
        // S_c_frz's 236.15 K gate is shown unreachable and S_nuc is gated on
        // ice == 0. It needs BOTH
        //     N_i > 0        <=>  236.15 < T <= 273.15   (depositionThrottle)
        //     c > q_Ice            vapour supersaturated over ice
        // so counting the overlap decides whether ice production is blocked by
        // geometry (no cells satisfy both) or by magnitude (cells qualify but
        // the sinks win). Those call for different repairs, and max S_i =
        // 0.000000 exactly does not distinguish them.
        long long n_window = 0, n_ssi = 0, n_both = 0;
        double ssi_max = 0.0;
        #pragma omp parallel for collapse(2) schedule(static) \
                reduction(+:n_window,n_ssi,n_both) reduction(max:ssi_max)
        for(int i = 0; i < m.im; i++){
            for(int j = 0; j < m.jm; j++){
                for(int k = 0; k < m.km; k++){
                    const double T = m.t.x[i][j][k] * m.t_0;
                    const bool in_win = (T <= 273.15 && T > 236.15);
                    const double qI = IceSchemeCommon::qSatIce(m, T, i, j, k);
                    const double ss = m.c.x[i][j][k] - qI;
                    if(in_win) n_window++;
                    if(ss > 0.0) n_ssi++;
                    if(in_win && ss > 0.0){ n_both++; ssi_max = std::max(ssi_max, ss); }
                }
            }
        }
        cout << "            S_i_dep gate: N_i window (236.15 < T <= 273.15) "
             << n_window << " cells,  c > q_Ice " << n_ssi
             << " cells,  BOTH " << n_both << endl;
        cout << "            max (c - q_Ice) inside the window = "
             << std::scientific << std::setprecision(3) << ssi_max
             << " kg/kg" << std::defaultfloat << endl;

        // WHY is c never above q_Ice? In a cell holding SUPERCOOLED LIQUID the
        // air is at liquid saturation, and q_sat(liquid) > q_sat(ice) below
        // freezing — that is the whole basis of Wegener-Bergeron-Findeisen. So
        // c > q_Ice must hold in every one of those cells, and it holds in none.
        // Print the actual numbers rather than infer further.
        double cw_c_min = 1e30, cw_c_max = 0.0;
        double qi_min = 1e30, qi_max = 0.0, qw_min = 1e30, qw_max = 0.0;
        double rat_min = 1e30, rat_max = 0.0;
        long long n_s = 0;
        #pragma omp parallel for collapse(2) schedule(static) \
                reduction(min:cw_c_min,qi_min,qw_min,rat_min) \
                reduction(max:cw_c_max,qi_max,qw_max,rat_max) reduction(+:n_s)
        for(int i = 0; i < m.im; i++){
            for(int j = 0; j < m.jm; j++){
                for(int k = 0; k < m.km; k++){
                    const double T = m.t.x[i][j][k] * m.t_0;
                    if(!(T < 273.15 && m.cloud.x[i][j][k] > 1.0e-6)) continue;
                    const double cv = m.c.x[i][j][k];
                    const double qI = IceSchemeCommon::qSatIce(m, T, i, j, k);
                    const double qW = IceSchemeCommon::qSatWater(m, T, i, j, k);
                    n_s++;
                    cw_c_min = std::min(cw_c_min, cv);  cw_c_max = std::max(cw_c_max, cv);
                    qi_min   = std::min(qi_min, qI);    qi_max   = std::max(qi_max, qI);
                    qw_min   = std::min(qw_min, qW);    qw_max   = std::max(qw_max, qW);
                    if(qI > 0.0){ const double r = cv/qI;
                        rat_min = std::min(rat_min, r); rat_max = std::max(rat_max, r); }
                }
            }
        }
        cout << "            in the " << n_s << " supercooled-liquid cells:"
             << std::scientific << std::setprecision(3) << endl;
        cout << "               c      " << (n_s?cw_c_min:0.0) << " .. " << cw_c_max << endl;
        cout << "               q_Ice  " << (n_s?qi_min:0.0)   << " .. " << qi_max << endl;
        cout << "               q_Wat  " << (n_s?qw_min:0.0)   << " .. " << qw_max << endl;
        cout << "               c/q_Ice " << (n_s?rat_min:0.0) << " .. " << rat_max
             << std::defaultfloat << endl;

        // DID SaturationAdjustment REACH ITS OWN TARGET? Its target is the condensate-
        // weighted mix q_v_target = (q_c*q_sat + q_i*q_Ice)/(q_c + q_i), recomputable
        // here from the same fields. Two readings are distinguishable:
        //   c/q_v_target ~ 1  -> it converged, and the target itself sits below q_Ice,
        //                        so S_i_dep could never fire by construction.
        //   c/q_v_target << 1 -> it did NOT converge and left the cell far from
        //                        saturation; the blockage is a failure to relax.
        // q_Ice < q_sat below freezing, so with ANY cloud water present the mix is
        // strictly ABOVE q_Ice — which already argues against the first reading.
        double tg_min = 1e30, tg_max = 0.0, ct_min = 1e30, ct_max = 0.0;
        long long n_t = 0;
        #pragma omp parallel for collapse(2) schedule(static) \
                reduction(min:tg_min,ct_min) reduction(max:tg_max,ct_max) reduction(+:n_t)
        for(int i = 0; i < m.im; i++){
            for(int j = 0; j < m.jm; j++){
                for(int k = 0; k < m.km; k++){
                    const double T = m.t.x[i][j][k] * m.t_0;
                    if(!(T < 273.15 && m.cloud.x[i][j][k] > 1.0e-6)) continue;
                    const double qI = IceSchemeCommon::qSatIce(m, T, i, j, k);
                    const double qW = IceSchemeCommon::qSatWater(m, T, i, j, k);
                    const double qc = m.cloud.x[i][j][k], qi = m.ice.x[i][j][k];
                    const double qs = qc + qi;
                    const double tgt = (qs > 1e-12) ? (qc*qW + qi*qI)/qs
                                                    : ((T >= m.t_0) ? qW : qI);
                    if(!(tgt > 0.0) || !(qI > 0.0)) continue;
                    n_t++;
                    const double r_tg = tgt / qI;
                    const double r_ct = m.c.x[i][j][k] / tgt;
                    tg_min = std::min(tg_min, r_tg); tg_max = std::max(tg_max, r_tg);
                    ct_min = std::min(ct_min, r_ct); ct_max = std::max(ct_max, r_ct);
                }
            }
        }
        cout << std::scientific << std::setprecision(3)
             << "               q_v_target/q_Ice " << (n_t?tg_min:0.0) << " .. " << tg_max << endl;
        cout << "               c/q_v_target     " << (n_t?ct_min:0.0) << " .. " << ct_max
             << "   over " << n_t << " cells" << std::defaultfloat << endl;
    }
}
}
/*
*
*/
// THE SKIN TEMPERATURE OF A GREY ATMOSPHERE IS NOT ITS EFFECTIVE TEMPERATURE.
//
// Ported from ATHAD, README item 67 there. Both sites that set t_skin — the startup estimate
// in the composition printout and the fixed-point relaxation in updateSkinTemperature() —
// used to solve
//
//     sigma * t_skin^4 = absorbed SW + geothermal = F                             (WRONG)
//
// which is the definition of the EFFECTIVE EMISSION temperature T_eff: the temperature a
// black body would need to radiate the planet's whole budget. It is not the temperature of
// the top of the column. The optically thin top sees no downward flux at all, so it absorbs
// only the upward stream and re-emits half of it up and half of it down:
//
//     sigma * T_skin^4 = F / 2   ->   T_skin = T_eff / 2^(1/4)                    (RIGHT)
//
// THE PRECONDITION WAS CHECKED IN THIS TREE, NOT ASSUMED. The grey skin result is exact only
// if no shortwave is absorbed inside the column. Here SW_abs appears in exactly one place,
// MultiLayerRadiation's surface energy balance, and nowhere in the column — so the atmosphere
// is a pure grey long-wave medium over a shortwave-heated surface, the classical skin problem,
// and F/2 is the exact answer rather than a fit.
//
// This model already contains that result, twice, in the file the prescription overwrites.
// MultiLayerRadiation's flux sweep reduces at the top, where dn -> 0, to sigma*T^4 = up/2 —
// and its comment says so in as many words. The direct solver's validated eps -> 0 limit is
// T_i = T_s/2^(1/4), the same factor. So the radiation solver and the prescription that
// overwrites its answer disagree by 2^(1/4), and the prescription wins every iteration.
//
// WHY IT MATTERS MORE THAN 2^(1/4) SUGGESTS. densities() sets the whole upper column to
// max(t_skin, T_ad), so the lid is exactly t_skin and the reported OLR descends onto
// sigma*t_skin^4. Choosing t_skin so that sigma*t_skin^4 equals F makes "OLR -> absorbed" an
// ALGEBRAIC IDENTITY: the budget closes because the top was assigned the temperature at which
// it closes. In ATHAD that identity was the whole of its "the energy balance closes to
// -1.26 W/m2"; corrected, that model absorbs 271 W/m2 and emits 147.
//
// WHAT DOES NOT TRANSFER FROM ATHAD: the SIZE. ATHAD is 250 bar and this is a different
// column, so the defect and its repair transfer but the magnitude does not — measure it here
// before quoting a number.
//
// Default ON, matching ATHAD. ATM_SKIN_GREY=0 restores the old behaviour for A/B.
// ATM_CLOUD_PROBE=1 (print-only, default 0; ported 2026-12-02 from ATHAD_PERID 1675dc1 .. 063ecbd) -- WHAT TURNS VAPOUR INTO CLOUD
// (written there for register row PERID-SUBSAT-CLOUD).
// The lower levels fall below saturation while holding cloud that should evaporate. At every stage of groundProbe() (plus
// two of its own) this takes the mean round the equator (j = (jm-1)/2, k = 1..km-2, off the k = 0 seam) of T, vapour,
// cloud water and ice at levels 1-8, and sums per stage the change since the previous stage. The chain is continuous, so
// the stage sums add up to each level's total change since the first call. Also kept: the state AFTER each stage in the
// printing iteration, with the mean of c / q_sat(T, p) there, i.e. the saturation THAT stage leaves behind. Printed at
// iterations 1-3, at the diagnostic stride and at the last iteration. ATM_CLOUD_PROBE_I=<i> (default 1): the first of the
// 8 levels. ATM_CLOUD_PROBE_J=<j,j,..> (default: the equator row): the rows (j = 0 is 90 N), one block each. Reads only.
// ATM_CLOUD_PROBE_K=<k> (2026-12-02, register row PERID-POLAR-ICE): one longitude column k instead of the mean over k = 1..km-2.
// That mean includes k = 1 and km-2, which carry the longitude seam's values: at 86 N, 14.6 km, it 40 their ice is ~7000x the
// interior's, enough to dominate the mean. Unset: the mean, as before.
static void cloudProbe(cAtmosphereModel& m, const char* stage, int iter_n, int nm)
{
    static const bool on = [](){ const char* e = getenv("ATM_CLOUD_PROBE"); return e && atoi(e) != 0; }();
    if (!on) return;
    static const int L0 = [](){ const char* e = getenv("ATM_CLOUD_PROBE_I"); const int v = e ? atoi(e) : 1; return v > 0 ? v : 1; }();
    const int NL = 8, NF = 4;                                           // fields: T [K], c, cloud, ice [g/kg]
    struct Acc { double d[8][4] = {}; double st[8][5] = {}; long calls = 0; };
    struct Row { int j = 0; double prev[8][4] = {}; bool have_prev = false; std::vector<std::string> order; std::map<std::string, Acc> acc; };
    static std::vector<Row> rows = [&m](){
        std::vector<Row> r;
        if (const char* e = getenv("ATM_CLOUD_PROBE_J"))
            for (const char* c = e; *c; ) {
                char* end = nullptr; const long v = strtol(c, &end, 10);
                if (end == c) { c++; continue; }
                if (v >= 1 && v < m.jm - 1) { Row x; x.j = (int)v; r.push_back(x); }
                c = end;
            }
        if (r.empty()) { Row x; x.j = (m.jm - 1) / 2; r.push_back(x); }
        return r; }();
    static const bool named = getenv("ATM_CLOUD_PROBE_J") != nullptr;
    static const int K1 = [&m](){ const char* e = getenv("ATM_CLOUD_PROBE_K"); if (!e) return -1;
        const int v = atoi(e); return (v >= 0 && v < m.km) ? v : -1; }();
    if (m.im < L0 + NL + 1) return;
    for (Row& R : rows) {
    const int j = R.j;
    char where[48];
    if (K1 >= 0) snprintf(where, sizeof(where), "j = %d, k = %d", j, K1);
    else         snprintf(where, sizeof(where), named ? "j = %d mean" : "equator mean", j);
    double now[8][5] = {};
    for (int l = 0; l < NL; l++) {
        const int i = L0 + l; int n = 0;
        const int k_lo = (K1 >= 0) ? K1 : 1, k_hi = (K1 >= 0) ? K1 + 1 : m.km - 1;
        for (int k = k_lo; k < k_hi; k++) {
            const double T = m.t.x[i][j][k] * m.t_0, c = m.c.x[i][j][k];
            const double qs = SaturationH2O::saturationMassFractionAt(T, m.p_stat.x[i][j][k],
                                  AtmMixture::M_nonwater(c, m.co2.x[i][j][k], m.m_comp.M_bg));
            now[l][0] += T;                     now[l][1] += 1e3 * c;
            now[l][2] += 1e3 * m.cloud.x[i][j][k]; now[l][3] += 1e3 * m.ice.x[i][j][k];
            now[l][4] += (qs > 0.0) ? c / qs : 0.0;
            n++;
        }
        for (int f = 0; f < 5; f++) now[l][f] /= n;
    }
    const std::string key(stage);
    if (!R.acc.count(key)) R.order.push_back(key);
    Acc& a = R.acc[key];
    for (int l = 0; l < NL; l++) {
        for (int f = 0; f < NF; f++) { if (R.have_prev) a.d[l][f] += now[l][f] - R.prev[l][f]; R.prev[l][f] = now[l][f]; }
        for (int f = 0; f < 5; f++) a.st[l][f] = now[l][f];
    }
    R.have_prev = true; a.calls++;
    if (key == "end of iteration" && (iter_n <= 3 || iter_n % m.diagnosticStride() == 0 || iter_n == nm)) {
        for (int l = 0; l < NL; l++) {
            double tot[4] = {};
            printf("      [cloud probe] iter %d level %d (%.0f m), %s: change per stage summed since the first call | state after the stage\n",
                   iter_n, L0 + l, m.get_layer_height(L0 + l), where);
            printf("      [cloud probe] %-42s %13s %13s %13s %13s | %11s %11s %11s %11s %8s %6s\n", "stage", "dT [K]", "dc [g/kg]",
                   "dcloud", "dice", "T [K]", "c", "cloud", "ice", "c/qsat", "calls");
            for (const std::string& kk : R.order) {
                const Acc& b = R.acc[kk];
                for (int f = 0; f < NF; f++) tot[f] += b.d[l][f];
                printf("      [cloud probe] %-42s %13.9f %13.9f %13.9f %13.9f | %11.6f %11.8f %11.8f %11.8f %8.5f %6ld\n", kk.c_str(),
                       b.d[l][0], b.d[l][1], b.d[l][2], b.d[l][3], b.st[l][0], b.st[l][1], b.st[l][2], b.st[l][3], b.st[l][4], b.calls);
            }
            printf("      [cloud probe] %-42s %13.9f %13.9f %13.9f %13.9f |\n", "TOTAL", tot[0], tot[1], tot[2], tot[3]);
        }
        fflush(stdout);
    }
    }
}

// ATM_MOIST_BUDGET=1 (print-only, default 0; register row HAD-RK-BASE; ported 2026-12-02 from ATHAD_PERID 0decc29 ff.; its
// moistSmooth(), which repeats ATHAD_PERID's ATM_MOIST_SMOOTH smoother, is not ported) -- WHICH PART OF THE MOIST BLOCK CHANGES THE TOTAL WATER.
// The same measure as ThermoAtm::waterBudget()'s "against FROZEN weights": per level the cos-lat mean of max(0, q), weighted by
// the air mass the level had at the reference (m_air_levels), in % of the reference water (so it compares with the drift).
// moistBudget() takes it for c, cloud, ice and gr after every part and prints the change per part; the parts are
// continuous, so they add up to post-RK4 -> post-moist. moistSmooth() repeats a smoother call on a COPY, one direction at a
// time in damp_wiggles' own order (k, j, i), and keeps what each adds (ATHAD_PERID only). Reads only.
struct MoistBudget {
    static bool on(){ static const bool v = [](){ const char* e = getenv("ATM_MOIST_BUDGET"); return e && atoi(e) != 0; }(); return v; }
    static std::vector<double> levels(const cAtmosphereModel& m, const Array& q){          // % of the reference water, per level
        std::vector<double> o(m.im, 0.0);
        double w = 0.0, air = 0.0;
        for (int j = 0; j < m.jm; j++) w += std::cos((j / (double)(m.jm - 1) - 0.5) * M_PI) * m.km;
        for (int i = 0; i < m.im; i++) air += m.m_air_levels[i];
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < m.im; i++) {
            double a = 0.0;
            for (int j = 0; j < m.jm; j++) {
                const double cl = std::cos((j / (double)(m.jm - 1) - 0.5) * M_PI);
                for (int k = 0; k < m.km; k++) a += cl * std::max(0.0, q.x[i][j][k]);
            }
            o[i] = 100.0 * (a / w) * m.m_air_levels[i] / air / m.m_q_h2o_fixed_ref;
        }
        return o;
    }
    static double sum(const std::vector<double>& v){ double a = 0.0; for (double x : v) a += x; return a; }
};
// The air rows' water with the CURRENT air masses (cos-lat mean of sum dp q / g, mm), which the frozen weights only approximate.
static double moistAirMass(const cAtmosphereModel& m)
{
    double a = 0.0, w = 0.0;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:a,w)
    for (int j = 0; j < m.jm; j++)
        for (int k = 0; k < m.km; k++) {
            const double cl = std::cos((j / (double)(m.jm - 1) - 0.5) * M_PI);
            w += cl;
            for (int i = m.i_topography[j][k] + 1; i < m.im; i++) {
                const double d = (i < m.im - 1) ? m.p_stat.x[i][j][k] - m.p_stat.x[i+1][j][k] : m.p_stat.x[i][j][k];
                if (d > 0.0) a += cl * d * 100.0 / m.g * (std::max(0.0, m.c.x[i][j][k]) + std::max(0.0, m.cloud.x[i][j][k])
                                                        + std::max(0.0, m.ice.x[i][j][k]) + std::max(0.0, m.gr.x[i][j][k]));
            }
        }
    return a / w;
}
static void moistBudget(cAtmosphereModel& m, const char* stage, int iter_n)
{
    if (!MoistBudget::on() || m.m_air_levels.empty() || m.m_q_h2o_fixed_ref <= 0.0) return;
    static double prev[4], start[4], start_air, start_mm;
    static bool print = false;
    const Array* F[4] = { &m.c, &m.cloud, &m.ice, &m.gr };
    double now[4], air = 0.0;                                           // air: the same without the ground row (bcRadius sets its cloud)
    for (int n = 0; n < 4; n++) {
        const std::vector<double> L = MoistBudget::levels(m, *F[n]);
        now[n] = MoistBudget::sum(L); air += now[n] - L[0];
    }
    if (std::string(stage) == "post-RK4") {
        print = iter_n <= 4 || iter_n % m.diagnosticStride() == 0;
        if (print) printf("      [moist budget] iter %d, change of the total water per part, %% of the reference water (frozen weights)\n"
                          "      [moist budget] %-30s %13s %13s %13s %13s %13s\n"
                          "      [moist budget] %-30s %13.6f %13.6f %13.6f %13.6f %13.6f  (drift %+.6f)\n", iter_n, "part", "c", "cloud", "ice", "gr", "sum",
                          "post-RK4 (the level itself)", now[0], now[1], now[2], now[3], now[0]+now[1]+now[2]+now[3], now[0]+now[1]+now[2]+now[3]-100.0);
        if (print) printf("      [moist budget] iter %d, air rows only, post-RK4: %.9f\n", iter_n, air);
        for (int n = 0; n < 4; n++) prev[n] = start[n] = now[n];
        start_air = air;
        if (print) { start_mm = moistAirMass(m); printf("      [moist budget] iter %d, air rows only, current masses, post-RK4: %.9f mm\n", iter_n, start_mm); }
        return;
    }
    if (print) printf("      [moist budget] %-30s %+13.6f %+13.6f %+13.6f %+13.6f %+13.6f\n", stage, now[0]-prev[0], now[1]-prev[1], now[2]-prev[2],
                      now[3]-prev[3], now[0]+now[1]+now[2]+now[3]-prev[0]-prev[1]-prev[2]-prev[3]);
    for (int n = 0; n < 4; n++) prev[n] = now[n];
    if (std::string(stage) == "post-moist" && print)
        printf("      [moist budget] %-30s %+13.6f %+13.6f %+13.6f %+13.6f %+13.6f  (drift %+.6f)\n", "TOTAL post-RK4 -> post-moist", now[0]-start[0],
               now[1]-start[1], now[2]-start[2], now[3]-start[3], now[0]+now[1]+now[2]+now[3]-start[0]-start[1]-start[2]-start[3],
               now[0]+now[1]+now[2]+now[3]-100.0);
    if (std::string(stage) == "post-moist" && print)
    {
        printf("      [moist budget] iter %d, air rows only, post-moist: %.9f (change %+.9f)\n", iter_n, air, air - start_air);
        const double mm = moistAirMass(m);
        printf("      [moist budget] iter %d, air rows only, current masses, post-moist: %.9f mm (change %+.3e mm, %+.3e %%)\n", iter_n, mm, mm - start_mm, 100.0 * (mm / start_mm - 1.0));
    }
}

// ATM_GROUND_PROBE=1 (print-only, default 0) -- WHAT WRITES THE GROUND ROW (register row HAD-SURF-BC).
// The coupled ground (ATM_SFC_COUPLE=1, ACCEL 1) can move ~1e-8 K per iteration by its own balance, yet it fell
// ~2 K over 200 iterations, so something else writes t at i = 0. This snapshots t.x[0][j][k] at named stages of
// the time loop and accumulates, per stage, the change since the previous stage: the cos-lat weighted mean, the
// equator (j = (jm-1)/2, k = 0) and the north pole row (j = 0, k = 0), in K, plus the largest single |change|
// anywhere on the row. Stages are visited in loop order and the chain is continuous, so the stage sums add up to
// the row's total change. Printed at the diagnostic stride and at the last iteration. Reads only.
static void groundProbe(cAtmosphereModel& m, const char* stage, int iter_n, int nm)
{
    cloudProbe(m, stage, iter_n, nm);                                   // ATM_CLOUD_PROBE: the same stages
    static const bool on = [](){ const char* e = getenv("ATM_GROUND_PROBE"); return e && atoi(e) != 0; }();
    if (!on) return;
    struct Acc { double mean = 0.0, eq = 0.0, np = 0.0, maxabs = 0.0; long calls = 0; };
    static std::vector<double> prev;
    static std::vector<std::string> order;
    static std::map<std::string, Acc> acc;
    const int jm = m.jm, km = m.km;
    const size_t N = (size_t)jm * km;
    const double T0 = m.t_0;
    if (prev.empty()) {
        prev.resize(N);
        for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) prev[(size_t)j * km + k] = m.t.x[0][j][k] * T0;
    } else {
        double sw = 0.0, sd = 0.0, mx = 0.0;
        for (int j = 0; j < jm; j++) {
            const double w = cos((j / (double)(jm - 1) - 0.5) * M_PI);
            for (int k = 0; k < km; k++) {
                const size_t n = (size_t)j * km + k;
                const double T = m.t.x[0][j][k] * T0, d = T - prev[n];
                sw += w; sd += w * d; if (fabs(d) > mx) mx = fabs(d);
            }
        }
        const std::string key(stage);
        if (!acc.count(key)) order.push_back(key);
        Acc& a = acc[key];
        a.mean += sd / sw;
        a.eq   += m.t.x[0][(jm - 1) / 2][0] * T0 - prev[(size_t)((jm - 1) / 2) * km];
        a.np   += m.t.x[0][0][0] * T0 - prev[0];
        if (mx > a.maxabs) a.maxabs = mx;
        a.calls++;
        for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) prev[(size_t)j * km + k] = m.t.x[0][j][k] * T0;
    }
    if (std::string(stage) == "end of iteration" && (iter_n % m.diagnosticStride() == 0 || iter_n == nm)) {
        double tm = 0.0, te = 0.0, tp = 0.0;
        printf("      [ground probe] iter %d: change of t at i = 0 per stage, summed over the run [K]\n", iter_n);
        printf("      [ground probe] %-34s %12s %12s %12s %12s %6s\n", "stage", "mean(coslat)", "equator", "90N", "max|1 call|", "calls");
        for (const std::string& key : order) {
            const Acc& a = acc[key];
            tm += a.mean; te += a.eq; tp += a.np;
            printf("      [ground probe] %-34s %12.5f %12.5f %12.5f %12.3e %6ld\n", key.c_str(), a.mean, a.eq, a.np, a.maxabs, a.calls);
        }
        printf("      [ground probe] %-34s %12.5f %12.5f %12.5f\n", "TOTAL", tm, te, tp);
        fflush(stdout);
    }
}

static double skinTargetFromFlux(double F_net, double sigma)
{
    // Default 1. Set ATM_SKIN_GREY=0 for the legacy sigma*T^4 = F behaviour.
    static const bool grey_skin = [](){
        const char* e = getenv("ATM_SKIN_GREY"); return e ? atoi(e) != 0 : true; }();
    return std::pow(F_net / ((grey_skin ? 2.0 : 1.0) * sigma), 0.25);
}

/*
*
*/
void cAtmosphereModel::LoadConfig(const char *filename){
    XMLDocument doc;
    XMLError err = doc.LoadFile(filename);
    if(err){
        doc.PrintError();
        throw std::invalid_argument("   couldn't load config file inside cAtmosphereModel");
    }
    XMLElement *atom = doc.FirstChildElement("atom");
    if(!atom){
        return;
    }
    XMLElement* elem_common = doc.FirstChildElement("atom")->FirstChildElement("common");
    if(!elem_common){
        return;
    }
    XMLElement* elem_atmosphere = doc.FirstChildElement("atom")->FirstChildElement("atmosphere");
    if(!elem_atmosphere){
        return;
    }
#include "AtmosphereLoadConfig.cpp.inc"

    initComposition();
}
/*
*
*/
// Resolve the configured mole fractions into the mass fractions, molar masses and gas
// constants the physics actually uses, and report them. Called once, at the end of
// LoadConfig, so every later consumer sees a populated m_comp.
// The background opacity the radiation should use: the composition-weighted per-species value
// by default, or the single lumped kappa_bg when ATM_BG_LUMPED=1. One accessor so the radiation
// and the diagnostics cannot disagree about which is in force.
double cAtmosphereModel::kappaBackground() const {
    static const bool lumped = [](){
        const char* e = getenv("ATM_BG_LUMPED"); return e && atoi(e) != 0; }();
    return lumped ? kappa_bg : m_kappa_bg_eff;
}
/*
*
*/
void cAtmosphereModel::initComposition(){

    m_comp = AtmMixture::resolve(x_H2O, x_CO2, x_N2, x_CH4,
                                 x_NH3, x_H2,  x_CO, x_SO2);

    // The reference non-water carrier for AtmMixture::q_CO2_of, from c_0 — the water mass
    // fraction that co2_0 is quoted at. Set here, once, and NOT inside resolve(): see the
    // note at carrierRef() for what happened when it lived there.
    AtmMixture::carrierRef() = 1.0 - c_0;

    // Composition-weighted background opacity. One number, because the six background gases
    // are in fixed proportion.
    const double kap[6] = { kappa_N2, kappa_CH4, kappa_NH3, kappa_H2, kappa_CO, kappa_SO2 };
    m_kappa_bg_eff = 0.0;
    for (int i = 0; i < 6; i++) m_kappa_bg_eff += m_comp.f_bg[i] * kap[i];

    cout << endl << endl << "      AGCM: atmospheric composition (ATHAD)" << endl << endl;
    cout.precision(6);
    cout << "        species    mole frac.    mass frac." << endl;
    auto line = [&](const char* n, double x, double q){
        cout << "        " << setw(8) << left << n << resetiosflags(ios::left)
             << setw(12) << fixed << x << setw(14) << q << endl;
    };
    line("H2O", x_H2O, m_comp.q_H2O);
    line("CO2", x_CO2, m_comp.q_CO2);
    line("bkgnd", 1.0 - x_H2O - x_CO2, m_comp.q_bg);
    cout << endl;
    cout << "        mean molar mass ......... M_mean = " << m_comp.M_mean * 1.0e3 << " g/mol" << endl;
    cout << "        mixture gas constant .... R_mix  = " << m_comp.R_mix  << " J/(kg K)" << endl;
    cout << "        background molar mass ... M_bg   = " << m_comp.M_bg * 1.0e3 << " g/mol" << endl;
    cout << "        background gas constant . R_bg   = " << m_comp.R_bg   << " J/(kg K)" << endl;

    // The mole fractions are a hand-entered table; a typo that makes them sum to
    // something other than 1 would silently rescale every derived property.
    if(!m_comp.valid){
        cout << endl << "      ERROR: mole fractions sum to " << m_comp.x_sum
             << ", not 1. Fix x_* in param.py." << endl;
        throw std::invalid_argument("   ATHAD: atmospheric mole fractions do not sum to 1");
    }

    // R_Air is the CONFIGURED background gas constant; m_comp.R_bg is the one implied by
    // the mole fractions. They are independent inputs, so a composition edit that forgets
    // R_Air would leave the two disagreeing and the barometric profile subtly wrong.
    if(std::fabs(R_Air - m_comp.R_bg) > 1.0){
        cout << endl << "      WARNING: R_Air = " << R_Air
             << " J/(kg K) disagrees with the background gas constant implied by the mole "
             << "fractions, R_bg = " << m_comp.R_bg << " J/(kg K)." << endl;
    }

    // The reference density must reproduce the intended surface pressure, since
    // p_stat.x[0] is built as 1e-2*(r_air*R_mix*T) and NOT from p_0. R_mix, not R_Air:
    // r_air was calibrated as p/(R_mix*T), so the background constant would give 204 bar.
    const double p_surf_implied = 1.0e-2 * r_air * m_comp.R_mix * t_surf_equator;
    cout << "        implied equatorial surface pressure = " << p_surf_implied * 1.0e-3
         << " bar, p_0 = " << p_0 * 1.0e-3 << " bar" << endl;
    if(std::fabs(p_surf_implied - p_0) > 0.01 * p_0){
        cout << "      WARNING: r_air is inconsistent with p_0 by more than 1%. "
             << "Set r_air = p_0*1e2/(R_mix*t_surf_equator) = "
             << p_0 * 1.0e2 / (m_comp.R_mix * t_surf_equator) << " kg/m³." << endl;
    }

    // COSMO barometric lapse parameter. See param.py (cosmo_lapse_fraction) for why this
    // is derived and not the inherited constant 42 K.
    m_beta_cosmo = cosmo_lapse_fraction * m_comp.R_mix * t_surf_equator / cp_l;

    const double lapse_K_per_km = m_beta_cosmo * g / (m_comp.R_mix * t_surf_equator) * 1.0e3;
    const double adiabat_K_per_km = g / cp_l * 1.0e3;

    cout << "        COSMO lapse parameter ... beta   = " << m_beta_cosmo << " K" << endl;
    cout << "        near-surface lapse rate .......... = " << lapse_K_per_km
         << " K/km   (dry adiabat " << adiabat_K_per_km << " K/km)" << endl;

    // Skin temperature of the optically thin top, DERIVED from the energy budget rather
    // than prescribed.
    //
    // The top of the column is isothermal and radiative, and in equilibrium it must emit
    // what the planet absorbs: sigma*T_skin^4 = SW_absorbed + geothermal. Setting t_skin
    // by hand is circular — the first attempt took T_skin = (OLR/2sigma)^(1/4) from a
    // previously MEASURED OLR, and the model then dutifully reproduced an OLR of
    // sigma*T_skin^4, which says nothing except that the arithmetic is consistent.
    //
    // This is a one-shot estimate, not an iterated fixed point: the albedo it uses is the
    // clear-sky SURFACE value, whereas the cloud deck that forms above the condensation
    // level will raise it and lower the true balance. Closing that loop properly means
    // iterating t_skin against the model's own albedo, which updateSkinTemperature() does
    // from the first radiation call onward; this is only what can be said before it.
    //
    // TWO DEFECTS REPAIRED HERE 2026-08-20, both inside four lines of a printout:
    //
    //  (1) THE MEAN WAS THE AVERAGE OF THE TWO ENDPOINTS. short_wave_radiation[] is a
    //      parabola in latitude, P(phi) = pole + (equator - pole)*(1 - (2*phi/pi)^2), and
    //      the planetary mean of a flux is its COS(LATITUDE)-WEIGHTED mean, not the mean of
    //      its endpoints. That weighting integrates in closed form:
    //
    //          int_0^(pi/2) (1 - (2*phi/pi)^2) cos(phi) dphi / int_0^(pi/2) cos(phi) dphi
    //              = 8/pi^2 = 0.810569
    //
    //      so the mean is equator*(8/pi^2) + pole*(1 - 8/pi^2). At 298/0 that is 241.55
    //      W/m2 = S/4 for S = 0.71*1361, which is precisely what param.py says the pair was
    //      FITTED to deliver. The endpoint average gave 149.0, i.e. 61.7 % of it, so this
    //      line lit the planet with three fifths of the model's own insolation and printed
    //      287.08 W/m2 / 266.75 K where the honest figures are 372.23 W/m2 / 284.64 K.
    //      planetaryShortWave() has always weighted correctly, so nothing but this estimate
    //      was affected — but this estimate is what judges the configured t_skin, and it
    //      was 17.9 K out.
    //
    //  (2) THE ALBEDO WAS A BARE 0.08 COMMENTED "molten surface". It duplicated
    //      albedo_surface, the config parameter that exists for exactly this, and it was
    //      inherited unchanged into ATHAD_COND, whose surface is a 240 C OCEAN rather than
    //      a silicate melt. param.py's own complaint about albedo_pole/albedo_equator being
    //      "configuration theatre" applies in reverse: a literal beside a parameter of the
    //      same meaning is a second source of truth, and it is the one nobody edits.
    {
        // 8/pi^2 — the cos(latitude) weight of the insolation parabola. See above.
        constexpr double w_cos = 0.8105694691387022;
        const double sw_mean   = w_cos * rad_equator_short + (1.0 - w_cos) * rad_pole_short;
        const double absorbed  = (1.0 - albedo_surface) * sw_mean + geothermal_flux;
        const double t_skin_eq = skinTargetFromFlux(absorbed, sigma);

        cout << "        TOA insolation (cos-weighted) .... = " << sw_mean << " W/m2"
             << "   (equator " << rad_equator_short << ", pole " << rad_pole_short << ")" << endl;
        cout << "        absorbed SW + geothermal ......... = " << absorbed << " W/m2"
             << "   (clear-sky surface albedo " << albedo_surface << ")" << endl;
        cout << "        implied skin temperature ......... = " << t_skin_eq << " K"
             << "   (configured t_skin = " << t_skin << " K)" << endl;
        if(std::fabs(t_skin_eq - t_skin) > 5.0)
            cout << "      NOTE: configured t_skin differs from the energy-balance value by "
                 << std::fabs(t_skin_eq - t_skin) << " K. The top of the column will emit at the "
                 << "configured value, so the OLR will follow it rather than the budget." << endl;
    }

    cout << "        rotation rate ... omega = " << omega << " rad/s  ("
         << (2.0 * M_PI / omega) / 3600.0 << " h day, "
         << omega / 7.292e-5 << "x modern)" << endl;

    cout << "        text diagnostics every " << diagnosticStride() << " iterations"
         << (diagnostic_stride > 0 ? "  (set explicitly)" : "  (auto: nm = ")
         << (diagnostic_stride > 0 ? "" : std::to_string(nm) + ")") << endl;

    cout << endl << "      AGCM: atmospheric composition ended" << endl << endl;
}
/*
*
*/
// Cos(latitude)-weighted shortwave budget over the sphere, using the model's OWN albedo.
//
// The weight is cos(latitude) with latitude taken from j/(jm-1), which is the same weight
// AtomUtils::GetMean_2D uses — written here in a form that does not assume jm == 181, as
// the node-weight table does.
bool cAtmosphereModel::planetaryShortWave(double& albedo_mean, double& sw_mean,
                                          double& absorbed_mean) const
{
    albedo_mean = sw_mean = absorbed_mean = 0.0;
    if((int)short_wave_radiation.size() != jm || jm < 2 || km < 1) return false;

    double w_sum = 0.0, alb_w = 0.0, sw_w = 0.0, abs_w = 0.0, alb_max = 0.0;
    for(int j = 0; j < jm; j++){
        const double w = std::cos((j / (double)(jm - 1) - 0.5) * M_PI);
        double alb_k = 0.0;
        for(int k = 0; k < km; k++) alb_k += albedo.y[j][k];
        alb_k /= (double)km;
        alb_max = std::max(alb_max, alb_k);

        w_sum += w;
        alb_w += w * alb_k;
        sw_w  += w * short_wave_radiation[j];
        abs_w += w * (1.0 - alb_k) * short_wave_radiation[j];
    }
    if(!(w_sum > 0.0)) return false;

    albedo_mean   = alb_w / w_sum;
    sw_mean       = sw_w  / w_sum;
    absorbed_mean = abs_w / w_sum;

    // Before the first MultiLayerRadiation call albedo.y is all zeros, which would report a
    // perfectly black planet rather than "not measured yet".
    return alb_max > 0.0;
}
/*
*
*/
// One relaxation step of the t_skin fixed point.
//
// t_skin is the temperature of the isothermal top that ThermoAtm::densities() imposes
// wherever the adiabat falls below it. That top is optically thick, so the emission level
// sits there and the OLR the model reports is identically sigma*t_skin^4 — verified by
// running the model at 254 K and at 240 K and getting 236.01 and 188.13 W/m2, against
// sigma*T^4 = 236.01 and 188.13. Prescribing t_skin therefore prescribes the OLR.
//
// This does not repair that. What it repairs is the CONSISTENCY of the prescription: the
// configured 254 K came from a one-shot estimate using the clear-sky albedo (0.08), while
// the model's own albedo is ~0.50, so the planet was emitting 236 W/m2 while absorbing
// 204 — a 32 W/m2 imbalance that no amount of running would close, because nothing in the
// model could move t_skin. Iterating it against the model's own albedo closes the budget.
// The budget is then closed BY CONSTRUCTION and is not a test of anything; what the model
// still genuinely computes is the albedo, the optical depth and where water condenses.
//
// Making the OLR a real output means letting the top find its own temperature radiatively
// instead of having densities() re-impose it every iteration. See the README.
void cAtmosphereModel::updateSkinTemperature(bool report)
{
    if(t_skin_relax <= 0.0) return;

    double alb_mean = 0.0, sw_mean = 0.0, abs_mean = 0.0;
    if(!planetaryShortWave(alb_mean, sw_mean, abs_mean)) return;

    const double in_mean = abs_mean + geothermal_flux;
    if(!(in_mean > 0.0)) return;

    const double target = skinTargetFromFlux(in_mean, sigma);
    const double t_old  = t_skin;
    t_skin += std::min(1.0, t_skin_relax) * (target - t_skin);

    if(report)
        cout << "      AGCM: t_skin " << std::fixed << std::setprecision(2) << t_old
             << " -> " << t_skin << " K   (fixed-point target " << target
             << " K from albedo " << std::setprecision(4) << alb_mean
             << ", absorbed + geothermal " << std::setprecision(2) << in_mean << " W/m2)"
             << endl;
}
/*
*
*/
// THE definition of the grid coordinates — see the declaration in cAtmosphereModel.h.
//
// This used to be written in three places with two different meanings, which is a trap rather
// than a redundancy:
//   cAtmosphereModel::RunTimeSlice   rad.Coordinates(im, r0, dr)      the real coordinate
//   UtilsAtm::resetArrays            rad.initArray_1D(im, 1.0)        a debug sentinel
//   MoistConvection::precompute      rad.Coordinates(im, r0, dr)      the real coordinate, again
// The order saved it: resetArrays runs before RunTimeSlice sets the coordinate, so the sentinel
// was always overwritten. But the sentinel value 1.0 is exactly r0, so had the order ever changed
// the metric would have collapsed to r = 1 everywhere and still looked plausible. And the
// MoistConvection copy re-imposes r0/dr on every call, so a change made at the RunTimeSlice site
// alone would have been silently undone once per iteration.
void cAtmosphereModel::initGridCoordinates(){
    rad.Coordinates(im, r0, dr);
    the.Coordinates(jm, the0, dthe);
    phi.Coordinates(km, phi0, dphi);
}
/*
*
*/
// Does the radius the CORE metric uses equal the radius the PHYSICS uses?
//
// Right now it does not, and this reports by how much rather than aborting, because the mismatch
// is the model's present state and not a fresh regression:
//
//   The core. RungeKutta_Atm_Turb sets geo.rm = rad.z[i] and inv_rm = 1/rm, and RHS_Atm_Turb uses
//   that as the PLANETARY radius in v/r d/dthe, 1/(r sinthe) d/dphi and in every Laplacian. With
//   r0 = 1.0 and dr = 0.025 over im = 41, rad.z runs 1.0 .. 2.0.
//
//   The physics. ThermoAtm (r_Earth_m, rad_Earth), MoistConvection ((r_Earth*1e3 + height)*costhe)
//   and MinMax_Atm (a = r_Earth*1000) all use the configured r_Earth = 6370.001 km.
//
//   The scaling. Every nondimensional coefficient in RHS_Atm_Turb — coeff_u_p, coeff_MC_*, coeff_S,
//   coeff_L, nue_max, force_nd — divides by L_atm, the 400 m RADIAL GRID STEP.
//
// In units of L_atm the Earth's radius is 6.370e6/400 = 15925, and the core puts 1.0 there. So the
// horizontal metric terms are ~16000x too large, and force_nd = omega*L_atm/u_0 is the same factor
// too small against the length-consistent omega*r_Earth/u_0 ~ 58. That is the arithmetic behind the
// note at RHS_Atm_Turb.cpp and behind ATM_CORIOLIS_SCALE having existed at all (now removed).
//
// Set ATM_METRIC_STRICT=1 to make the mismatch fatal instead of merely loud — for use AFTER the
// metric is made consistent, so it cannot drift back apart unnoticed.
// ATM_METRIC_RADIUS=<km> — opt-in, default off (bit-identical when unset).
//
// Gives the HORIZONTAL metric the planetary radius it is supposed to have. What it does NOT do is
// move rad.z, and that restraint is the whole design: rad.z is not only a radius, it is also the
// stretched radial coordinate that exp_rm = 1/(rm+1) and init_layer_heights are built on. Shifting
// it to 397.5 would divide every radial derivative by ~200 and send exp(zeta*(rad.z-1)) to
// overflow. Only the 1/r factors move; exp_rm stays a function of the grid coordinate.
//
// The value is the radius in km, so ATM_METRIC_RADIUS=6370 is the Earth. Converted to rad.z units
// with metricShellLength(), which is ~16 km per unit, so r0 lands at ~397.5 instead of 1.0.
// DEFAULT SINCE 2026-07-28: on, at the configured r_Earth. Unset means "use the real radius";
// ATM_METRIC_RADIUS=0 restores the old rad.z ~ 1.5 metric for A/B work.
//
// The evidence for flipping it, all measured at 20 iterations against the old default:
//   the radial wind stops being pumped   rms(u) 0.01816 -> 0.00124, p_dyn max 0.2452 -> 0.00108
//   the zonal wind is untouched          rms(w) 0.848 -> 0.858, temperature within 0.3 %
//   the eddy viscosity becomes physical  mean nu_T 1.45 -> 6.33 m2/s, max 22 -> 279 m2/s, and the
//                                        nue_max cap (1000 m2/s) goes from 2.2 % to 27.9 % used,
//                                        so it still does not bind. k is unchanged (-3 %); what
//                                        changed is omega, which fell 7.4x once the ~400x
//                                        inflated horizontal shear stopped feeding its production
//                                        and stopped holding the SST limiter down (median
//                                        nue/(k/omega) 0.026 -> 0.144).
// A mean eddy viscosity of 6 m2/s with boundary-layer peaks near 280 is the right order for the
// atmosphere; 1.45 was too small. The rise is a suppression being removed, not energy appearing.
void cAtmosphereModel::initMetricRadius(){
    static const double r_km = [this](){
        const char* e = getenv("ATM_METRIC_RADIUS");
        return e ? atof(e) : r_Earth; }();
    if(r_km <= 0.0){
        m_metric_r0 = 0.0;
        cout << "      AGCM: ATM_METRIC_RADIUS = 0 - horizontal metric left on the grid"
             << " coordinate (pre-2026-07-28 behaviour)" << endl;
        return;
    }

    const double L_unit = metricShellLength();
    m_metric_r0 = (L_unit > 0.0) ? (r_km * 1.0e3 / L_unit) : 0.0;

    cout << "      AGCM: ATM_METRIC_RADIUS = " << r_km << " km, one rad.z unit = "
         << L_unit << " m  ->  metric r0 = " << m_metric_r0
         << " (grid r0 stays " << rad.z[0] << ")" << endl;
}
/*
*
*/
void cAtmosphereModel::checkMetricConsistency() const {
    // ONE rad.z unit in metres — the shell thickness (~16 km), NOT L_atm. See metricShellLength().
    // An earlier version of this check used L_atm and therefore reported 15925 instead of 397.5;
    // the two readings differ by exactly 1/dr = 40.
    const double L_unit = metricShellLength();
    const double r_metric_m = metricRadius(rad.z[0]) * L_unit;   // radius the core metric implies [m]
    const double r_planet_m = r_Earth * 1.0e3;                   // radius the physics uses        [m]
    const double r0_consistent = r_planet_m / L_unit;            // what the metric r0 would have to be
    const double ratio = (r_metric_m > 0.0) ? r_planet_m / r_metric_m : 0.0;

    // 1 per mille is well inside anything a deliberate choice would produce.
    const bool consistent = std::fabs(ratio - 1.0) < 1.0e-3;

    cout << endl
         << "      AGCM: metric check - core radius = " << r_metric_m << " m"
         << " (metric r0 " << metricRadius(rad.z[0]) << " x " << L_unit << " m per rad.z unit)"
         << ", physics radius r_Earth = " << r_planet_m << " m" << endl;

    if(consistent){
        cout << "      AGCM: metric check - consistent." << endl;
        return;
    }

    cout << "      AGCM: metric check - MISMATCH by a factor of " << ratio << "." << endl
         << "            The core metric (inv_rm in RHS_Atm_Turb) and the physics modules"
         << " (ThermoAtm, MoistConvection, MinMax_Atm) are using different planetary radii." << endl
         << "            Horizontal metric terms are too large and force_nd too small by that"
         << " factor." << endl
         << "            The metric r0 would have to be " << r0_consistent
         << " instead of " << metricRadius(rad.z[0])
         << " - set ATM_METRIC_RADIUS=" << (r_planet_m / 1.0e3) << " to do that." << endl;

    static const bool strict = [](){
        const char* e = getenv("ATM_METRIC_STRICT"); return e && atoi(e) != 0; }();
    if(strict){
        cout << "      AGCM: metric check - ATM_METRIC_STRICT is set, stopping." << endl;
        std::exit(1);
    }
}
// Is exp_rm the Jacobian of the radial stretch? It is documented as one at TurbulenceAtm.h
// ("exp_rm = 1/(rm+1) is the Jacobian of the radial coordinate transformation") and it is not.
// ATHAD README item 39 has the measurement; this is the check that keeps it visible. Ported
// 2026-08-18 -- it was live here, unmeasured, at the same zeta = 3.0.
//
// THE TEST IS UNIT-FREE, which is what makes it conclusive. Every radial derivative in the core
// is (index difference) * inv_2dr * exp_rm. For that to be d/dz_physical under ONE constant
// length normalisation — whatever that normalisation happens to be — the quantity
//
//     ratio(i) = [inv_2dr * exp_rm(i)] / [1 / (z[i+1] - z[i-1])]
//
// must be CONSTANT in i. Its spread is therefore not a units question and cannot be argued away
// by picking a different L_unit: any variation is a wrong metric SHAPE.
//
// exp_rm = 1/(rm+1) implies dz/d(rm) = rm+1, i.e. a QUADRATIC stretch z ~ (rm+1)^2/2, while
// init_layer_heights builds an EXPONENTIAL one, z = (exp(zeta*(rm-rad.z[0])) - 1)*L_atm. Over
// rad.z in [1,2] the quadratic form spans 1.5x and the exponential spans exp(zeta), so the two
// agree only near zeta = ln(1.5) = 0.405. At the shipped zeta = 3.0 the spread is 11.8x.
//
// It is NOT a function of im: 11.8x at im = 41 and 12.3x at im = 61, so refining the grid does
// not help and marginally hurts. zeta is the only lever short of replacing exp_rm outright,
// which touches ~91 sites across 10 files including the Poisson operator.
void cAtmosphereModel::checkRadialMetric() const {
    if(m_layer_heights.size() < (std::size_t)im) return;      // called before init_layer_heights

    static const bool verbose = [](){
        const char* e = getenv("ATM_METRIC_CHECK"); return e && atoi(e) != 0; }();

    // setprecision/fixed are sticky on the stream, so save and restore rather than leaving
    // every later diagnostic in whatever format this one wanted.
    const std::ios::fmtflags saved_flags = cout.flags();
    const std::streamsize    saved_prec  = cout.precision();

    const double inv_2dr = 1.0 / (2.0 * dr);
    double ratio_min = 0.0, ratio_max = 0.0;
    bool first = true;

    if(verbose){
        cout << endl
             << "      AGCM: radial metric check - is exp_rm the Jacobian of the stretch?" << endl
             << "         i    rad.z    exp_rm     z[km]  dz_true[km]    J_true[m]  J_code[-]"
             << "     ratio[m]" << endl;
    }

    for(int i = 1; i < im-1; i++){
        const double rm     = rad.z[i];
        const double exp_rm = metricExpRm(rm);
        const double dz2    = m_layer_heights[i+1] - m_layer_heights[i-1];       // [m]
        if(!(dz2 > 0.0)) continue;

        // ratio has units of metres: the length unit the core is implicitly working in at
        // this level. Constant iff exp_rm is the true Jacobian up to that one unit.
        const double ratio = (inv_2dr * exp_rm) * dz2;

        if(first){ ratio_min = ratio_max = ratio; first = false; }
        else { ratio_min = std::min(ratio_min, ratio); ratio_max = std::max(ratio_max, ratio); }

        if(verbose && (i % 4 == 1 || i == im-2)){
            const double J_true = zeta * L_atm * exp(zeta * (rm - rad.z[0]));    // dz/d(rad.z) [m]
            cout << "      " << setw(4) << i
                 << setw(9)  << setprecision(4) << fixed << rm
                 << setw(10) << setprecision(5) << exp_rm
                 << setw(10) << setprecision(1) << m_layer_heights[i] / 1000.0
                 << setw(13) << setprecision(3) << (m_layer_heights[i+1] - m_layer_heights[i]) / 1000.0
                 << setw(13) << setprecision(0) << J_true
                 << setw(11) << setprecision(3) << (1.0 / exp_rm)
                 << setw(13) << setprecision(1) << ratio << endl;
        }
    }

    if(first){ cout.flags(saved_flags); cout.precision(saved_prec); return; }
    const double spread = (ratio_min > 0.0) ? ratio_max / ratio_min : 0.0;

    // ln(1.5) is where the quadratic and exponential stretches span the same range over
    // rad.z in [1,2] — the zeta at which exp_rm would be right by construction.
    const double zeta_consistent = log(1.5);

    cout << "      AGCM: radial metric check - core length unit runs "
         << setprecision(0) << ratio_min << " m at the surface to "
         << ratio_max << " m at the top, spread " << setprecision(2) << spread
         << "x (1.00 = exp_rm is the Jacobian)." << endl;

    if(spread > 1.05){
        cout << "            NOT the Jacobian: exp_rm = 1/(rm+1) is a QUADRATIC stretch, the grid"
             << " is EXPONENTIAL (zeta = " << setprecision(3) << zeta << ")." << endl
             << "            Every radial derivative is mis-scaled by a factor varying "
             << setprecision(2) << spread << "x across the column, low at the surface."
             << endl
             << "            No length normalisation can absorb it. zeta = "
             << setprecision(3) << zeta_consistent
             << " would make exp_rm correct by construction; im does not move it." << endl
             << "            See ATHAD README item 39." << (verbose ? "" :
                " ATM_METRIC_CHECK=1 for the per-level table.") << endl;
    }

    cout.flags(saved_flags);
    cout.precision(saved_prec);
}
/*
*
*/
/*
*
*/
void cAtmosphereModel::RunTimeSlice(int Ma){

    #ifdef _OPENMP
        printf("\n\n   number of processors: %d\n\n", omp_get_num_procs());

    #pragma omp parallel
        {
            printf("   thread %d of %d in \"Desktop-Dell-XPS 8960\"\n", 
                omp_get_thread_num(), omp_get_num_threads());
        }
    #else
        printf("   OpenMP is not supported\n");
    #endif
        printf("   ended\n\n");




    cout << endl << endl << endl 
        << " ----------------------------- Ma = "  << Ma 
        << " million years back in time ------------------------------ " 
        << endl << endl;

    int start = AtomUtils::RunStart(at);

    m_current_time = m_time_list.insert(int(Ma)).first;

    use_presets(use_earthbyte_reconstruction, 
        use_NASA_temperature, use_NASA_velocity);

    UtilsAtm(*this).resetArrays();

    dt = dt_visc;                                                       //  no dimension; toggled to dt_inviscid during spin-up

    iter_n = 0;
    total_iter_count = 0;                                               // reset per time slice so the inviscid spin-up fires at the start of every Ma slice

    // "laminar" is the descriptive name for the no-turbulence path; accept the legacy
    // "none" and an empty string as synonyms so old configs keep working.
    if(turb_model.empty() || turb_model == "none") turb_model = "laminar";

    use_turbulence_model             = (turb_model != "laminar");
    use_k_epsilon_turbulence_model   = (turb_model == "k_epsilon");
    use_k_omega_turbulence_model     = (turb_model == "k_omega");
    use_k_omega_SST_turbulence_model = (turb_model == "k_omega_SST");

    initGridCoordinates();
    initMetricRadius();
    checkMetricConsistency();

    // SERIALISED DELIBERATELY. These two ran as concurrent omp sections, which forced
    // init_tropopause_layers() to invert the grid ANALYTICALLY rather than read
    // m_layer_heights -- it says so itself, "this routine runs in an omp section CONCURRENT
    // with init_layer_heights()". A pressure-placed grid (ATM_GRID_PRESSURE) has no analytic
    // inverse, so the table has to exist first. The two calls are O(im) and O(jm); the
    // parallelism bought nothing and cost a documented race hazard.
    init_layer_heights();
    init_tropopause_layers();

    // AFTER init_layer_heights: it compares exp_rm against the heights that call builds.
    checkRadialMetric();

    read_Atmosphere_Surface_Data(Ma);                                   // reading topography data and NASA measurements

    LandOceanFraction();
                                                // ratio of land to sea surface of the various time slices

    if(!use_NASA_velocity){
        VelocityInitializer(*this).compute();                           // construction of zonal initial velocities from measurements
    }

    // Skip the boundary-layer damping and the wiggle filter on the initial velocity
    // field when an inviscid spin-up is requested: those routines suppress exactly the
    // large-scale near-surface gradients that the Euler phase needs in order to organise
    // a global circulation. The viscous phase that follows will re-apply both.
//    if(inviscid_spinup_iters <= 0){
        BC_Atm(*this).bcVelSurfSur();                                   // velocities close to surfaces, resembling a boundary layer

        AtomUtils::damp_wiggles(u, &i_topography, true, true, true);
        AtomUtils::damp_wiggles(v, &i_topography, true, true, true);
        AtomUtils::damp_wiggles(w, &i_topography, true, true, true);
//    }

//    BC_Atm(*this).coastalCurrents();

    initTemperatureData(Ma);                                            // initialization of temperature, hydrostatic pressure and density of dry air, reconstruction of potential surface values
    damp_wiggles_t(t, i_topography);   // ATM_T_DAMP_GROUND (see the helper)

    // Snapshot the lid temperature (i=im-1) from the IC. bcRadius pins t at the lid
    // to this fixed reference so the isothermal stratospheric top stays constant
    // instead of drifting up via the former cubic top extrapolation.
    t_top_init.assign(jm, std::vector<double>(km, 0.0));
    for(int j = 0; j < jm; j++)
        for(int k = 0; k < km; k++)
            t_top_init[j][k] = t.x[im-1][j][k];

    // ATHAD_COND: the initial state is a FIXED POINT of three fields, not a sequence.
    //
    // In ATHAD each of these could be built once, in order, because none of them fed back:
    // the water field was uniform, the CO2 field was uniform, and the profile depended on
    // them only through constants. Here every arrow is live —
    //
    //     c   depends on T and p   (it is the saturation profile, initWaterWapour)
    //     co2 depends on c         (well mixed in the DRY air, co2Atmosphere)
    //     T,p depend on c and co2  (through R_mix, cp and the moist adiabat, densities)
    //
    // — so building them once, on the provisional profile initTemperatureData leaves, gives
    // a column that is nowhere saturated: the stored c belongs to the old temperatures and
    // sits ~20 % below the q_sat of the new ones. The moist adiabat in densities() then
    // never fires, the profile stays dry-adiabatic, and the model silently runs the physics
    // it was forked to stop running. That is how this was found.
    //
    // Iterating c and (T,p) against each other does NOT converge — see the long note in
    // ThermoAtm::densities(): it is a fixed point over the runaway-greenhouse feedback, and
    // it climbed 17 K between three passes and eight without settling. densities(true)
    // integrates the water profile in the same upward sweep as the temperature and the
    // pressure instead, which is one pass and exact.
    //
    // initWaterWapour still runs first, to lay down a starting c for the surface anchor and
    // for the levels the sweep does not diagnose; co2Atmosphere then follows c. Only the CO2
    // dependence is left iterating, and that one is weak (co2 enters through R and cp, not
    // through the latent heat), so two passes settle it to the fourth digit.
    initWaterWapour();
    initCO2();                                                          // uniform; q_CO2_of makes the dry-air ratio uniform
    for (int pass = 0; pass < 2; pass++) {
        // The CO2 half of this iteration is GONE. co2Atmosphere() had to run inside the loop
        // because the stored field was (1 - c)*f_CO2 and so chased c; the stored field is now
        // uniform and the dry-air ratio is applied on demand by AtmMixture::q_CO2_of, so
        // nothing about CO2 needs iterating. The passes remain for the water profile.
        ThermoAtm(*this).densities(true);                               // T, p AND the water profile
    }
    initCloudIce();
//    init_vapour_cloud();                                                // initialisation of water vapour and cloud/ice formation based on the temperature profile

//    goto Printout;

    SaturationAdjustment(*this).run();                                  // based on the initial distribution, recomputation of the cloud water and cloud ice formation in case of saturated water vapour detected
    dampMoist(ice,   p_stat, i_topography, false, "ice");               // ATM_MOIST_SMOOTH (see the helper)
    dampMoist(c,     p_stat, i_topography, true,  "c");                 // and ATM_C_DAMP_GROUND
    dampMoist(cloud, p_stat, i_topography, false, "cloud");

    ThermoAtm(*this).precipitableWater();

    switch(CategoryIceScheme){                                          // rain, snow graupel and precipitation production and reduction
        case -1: cout << endl << endl << endl                           // no CategoryIceScheme used
            << "  no CategoryIceScheme used" << endl;
                break;
        case 0: ZeroCatIceScheme(*this).run();                          // development of rain fall, water vapour and cloud water
                break;
        case 1: OneCatIceScheme(*this).run();                           // development of rain and snow fall, water vapour, cloud water and ice
                break;
        case 2: TwoCatIceScheme(*this).run();                           // development of rain and snow fall, water vapour, cloud water and ice
                break;
        case 3: ThreeCatIceScheme(*this).run();                         // development of rain and snow fall, water vapour, cloud water, ice and graupel
                break;
    }
    AtomUtils::damp_wiggles(P_rain, &i_topography, true, true, true);
    AtomUtils::damp_wiggles(P_snow, &i_topography, true, true, true);

//    goto Printout;

    convectionStep(*this, iter_n);                                      // ATM_CONV_SCHEME: moist adjustment (default) or Tiedtke

    AtomUtils::damp_wiggles(P_conv, &i_topography, true, true, true);
    AtomUtils::damp_wiggles(E_u,    &i_topography, true, true, true);
    AtomUtils::damp_wiggles(M_u,    &i_topography, true, true, true);
    AtomUtils::damp_wiggles(q_v_u,  &i_topography, true, true, true);
    AtomUtils::damp_wiggles(q_c_u,  &i_topography, true, true, true);
    AtomUtils::damp_wiggles(E_d,    &i_topography, true, true, true);
    AtomUtils::damp_wiggles(M_d,    &i_topography, true, true, true);
    AtomUtils::damp_wiggles(q_v_d,  &i_topography, true, true, true);

//    goto Printout;

    if(turb_model != "laminar") {
        TurbulenceAtm(*this).init();                                    // turbulence field initialisation (skipped in laminar mode)
        TurbulenceAtm(*this).run();                                     // call for turbulence models

        AtomUtils::damp_wiggles(tke,        &i_topography, true, true, true);
        AtomUtils::damp_wiggles(dis,        &i_topography, true, true, true);
        AtomUtils::damp_wiggles(nue,        &i_topography, true, true, true);
        AtomUtils::damp_wiggles(prod,       &i_topography, true, true, true);
        AtomUtils::damp_wiggles(tke_source, &i_topography, true, true, true);
        AtomUtils::damp_wiggles(dis_source, &i_topography, true, true, true);

    }

    UtilsAtm(*this) .precipitationSum();
    // ATHAD: initCO2() must run BEFORE densities(). The CO2 field is a mass fraction that
    // enters the local mixture gas constant R_of(c, co2), so a density built before it is set
    // uses R_of(c, 0) = 414.2 instead of 387.9 — a 7 % density error through the whole column.
    // On Earth the ordering was harmless because co2 was in ppm and never touched the density.
    initCO2();                                                          // INITIAL CO2 field
    ThermoAtm(*this).co2Column(true);                                   // column CO2 path + the conservation reference
    ThermoAtm(*this).waterBudget(true);                                 // total-water conservation reference
    ThermoAtm(*this).densities();
    ThermoAtm(*this).forces();
    ThermoAtm(*this).standAtm_DewPoint_HumidRel();                      // International Standard Atmosphere temperature profile, dew point temperature, relative humidity profile
    // ATM_WATER_PROBE=1 (default 0, print-only; ported 2026-12-02 from ATHAD_PERID 01e5950): the total-water budget on both
    // sides of waterVapourEvaporation(), here at set-up (the reference above is taken before it) and in the time loop at the
    // diagnostic stride.
    static const bool water_probe = [](){ const char* e = getenv("ATM_WATER_PROBE"); return e && atoi(e) != 0; }();
    if(water_probe) ThermoAtm(*this).waterBudget(true, "set-up, before waterVapourEvaporation");
    ThermoAtm(*this).waterVapourEvaporation();                          // correction of surface water vapour by evaporation
    if(water_probe) ThermoAtm(*this).waterBudget(true, "set-up, after waterVapourEvaporation");
    ThermoAtm(*this).latentSensibleHeat();                              // latent and sensible heat
    ThermoAtm(*this).vegetationLand();                                  // vegetation on land

    {   // ATHAD: hydrostatic sanity of the initial state, equator and pole. Placed after
        // co2Atmosphere() so every field the profile prints is populated.
        ThermoAtm probe(*this);
        probe.printColumnProfile((jm - 1) / 2, "equator");
        probe.printColumnProfile(4,            "near north pole");
        probe.printLevelSummary("initial state");
    }

//    UtilsAtm(*this) .valueLimitationAtm();                              // value limitation prevents local formation of NANs

    BC_Atm(*this).bcRadius();                                           // extrapolation in i-direction alomg grid boundaries
    BC_Atm(*this).bcTheta();                                            // extrapolation in j-direction alomg grid boundaries
    BC_Atm(*this).bcPhi();                                              // extrapolation in k-direction alomg grid boundaries

    BC_Atm(*this).bcScalarSurfSur();                                    // scalar variable at surfaces extrapolated by von Neumann
    BC_Atm(*this).bcSolidGround();                                      // values inside mountains

    // One-shot Helmholtz projection of the prescribed initial velocity.  The
    // analytical Hadley/Ferrel profile in VelocityInitializer is NOT divergence-
    // free; without this step the incremental projection in PressureSolverAtm
    // strips the dilatational component over the first ~100 iters and the
    // prescribed global circulation decays to noise (max u → <0.5 m/s by iter 150).
    // Doing the projection once here lets the time loop start from a clean
    // ∇·v = 0 state with the solenoidal part of the prescribed flow intact.
    PressureSolverAtm(*this).project_initial_velocity(200);

    UtilsAtm(*this).storeIntermediateData3D(1.0);
    UtilsAtm(*this).findResiduumAtm();


//    goto Printout;


    print_min_max_atm();
    ThermoAtm(*this).printDataAtm();

    UtilsAtm(*this).writeFile(bathymetry_name, output_path, false);     // printing files for ParaView, AtmosphereDataTransfer and AtmospherePlotData


    if(Ma == 0) run_3D_loop(Ma);                                        // iterational 3D loop to solve variables in 4-step Runge-Kutta time scheme

    cout << endl << endl;
    if(Ma > 0) run_3D_loop(Ma);                                         // iterational 3D loop to solve variables in 4-step Runge-Kutta time scheme
    cout << endl << endl;

/*
    Printout:
    print_min_max_atm();
    ThermoAtm(*this).printDataAtm();
    UtilsAtm(*this).writeFile(bathymetry_name, output_path, true);      // printing files for ParaView, AtmosphereDataTransfer and AtmospherePlotData
*/

    RunEnd(at, Ma, start);

    print_final_remarks();
}


/*
  Usage examples

  using namespace AtomUtils;

  // Horizontal wiggle damping (most common use case)
  AtomUtils::damp_wiggles(t, &i_topography, false, true, true);

  // Full 3D, two passes, reduced strength
  AtomUtils::damp_wiggles(cloud, &i_topography, true, true, true, 0.5, 2);

  // Vertical only, no topography mask
  AtomUtils::damp_wiggles(p_stat, nullptr, true, false, false);


    AtomUtils::damp_wiggles(u, &i_topography, true, true, true, 0.5, 2);
    AtomUtils::damp_wiggles(v, &i_topography, true, true, true, 0.5, 2);
    AtomUtils::damp_wiggles(w, &i_topography, true, true, true, 0.5, 2);

    AtomUtils::remove_peaks(BuoyancyForce, &i_bathymetry, true, true, true, 1.0, 2);


    temperature_NASA.printArray_2D(jm, km);
    temp_reconst.printArray_2D(jm, km);
    temp_landscape.printArray_2D(jm, km);

    t.printArray("AGCM", im, jm, km);
    c.printArray("AGCM", im, jm, km);
    cloud.printArray("AGCM", im, jm, km);
    P_rain.printArray("AGCM", im, jm, km);

    fft_gaussian_filter_3d(t,2);                                        // filter for smoothing temperature profiles, three grades of smoothing

    fft_gaussian_filter_3d(c,1);
    fft_gaussian_filter_3d(cloud,1);
    fft_gaussian_filter_3d(ice,1);

    fft_gaussian_filter_3d(P_rain,1);
    fft_gaussian_filter_3d(P_snow,1);
    fft_gaussian_filter_3d(P_graupel,1);
*/

/*
*
*/
void cAtmosphereModel::run_3D_loop(int Ma){ 

cout << endl << endl << endl << "      AGCM: run_3D_loop atm ..........................." << endl;

    // Held-Suarez relaxation target: snapshot the freshly-built initial temperature field
    // (used as-is by the LEGACY path; overwritten by MLR in the radiative path below).
    for (int i = 0; i < im; i++)
        for (int j = 0; j < jm; j++)
            for (int k = 0; k < km; k++)
                t_eq.x[i][j][k] = t.x[i][j][k];

    // ===== INTERACTIVE radiative target t_eq = MLR structure + CO2 surface forcing =====
    //
    // t_eq is the Held-Suarez relaxation target. MultiLayerRadiation computes the multi-layer
    // LW/SW radiative-equilibrium temperature (de-saturated water-vapour + tuned CO2 band
    // emissivity, albedo-reduced shortwave, tridiagonal solve) and we use it as t_eq — giving
    // t_eq a physical radiative/spatial structure (1). On TOP of it we add the CO2 climate
    // sensitivity (2): a Planck-equivalent shift dT_eq = lambda * 5.35*ln(C/C0) (Myhre 1998).
    // MLR's radiative-equilibrium leaves the SURFACE ~unchanged (its correction ~0 there), so
    // the CO2 band shapes OLR/the upper profile while the parametric shift supplies the surface
    // warming (3.7 W/m2/doubling) — complementary, not a surface double-count (option A).
    //
    // The radiation is INTERACTIVE: refresh_radiative_teq() re-solves MLR on the CURRENT field
    // both at start and every teq_refresh_stride iters, so t_eq tracks the evolving climate
    // (water-vapour feedback etc.) instead of being frozen at the initial state. MLR OVERWRITES
    // t with the RE field, so we back t up in t_eq, run MLR, then swap back — the dynamical t is
    // preserved and only the target t_eq is updated. MLR uses i_mount=0 (ignores topography);
    // BC_Atm handles sub-surface. See project_multilayer_radiation.
    // radiation_mode: 0 = legacy (no MLR; t_eq = Scotese snapshot + CO2 forcing),
    //                 1 = OPTION A (MLR radiative equilibrium -> t_eq target, refreshed every
    //                     teq_refresh_stride iters; Held-Suarez relaxes t toward it),
    //                 2 = OPTION B (MLR applied as a DIRECT radiative heating on T each iter:
    //                     operator-split relaxation of the dynamical t toward the RE field by
    //                     omega_rad. t_eq stays the Scotese snapshot + CO2 forcing so Held-
    //                     Suarez still supplies the mean-state APE and radiation heats T on top).
    //   3 = OPTION ii (DEFAULT): t_eq = Scotese snapshot + MLR CO2 PERTURBATION [MLR(C)-MLR(C0)].
    //       MLR now warms the surface with CO2 (surface energy balance), but its grey ABSOLUTE
    //       is ~7 K cold-biased; taking the DIFFERENCE MLR(C)-MLR(C0) cancels that bias and
    //       leaves the physical CO2 warming (surface ~+1.6 K/doubling + profile), added to the
    //       realistic observed baseline. Replaces the 5.35 parametric forcing (mode 0), no cold
    //       bias, no double-count. The parametric CO2 shift is now used ONLY in mode 0.
    //   4 = OPTION ii + SEED (DEFAULT): like mode 3, but the CO2 perturbation is ALSO added
    //       directly to the prognostic t (not only the t_eq target). The Held-Suarez relaxation
    //       is too gentle to transmit the t_eq shift to t within a single run (a co2x1/co2x2 pair
    //       otherwise differences to ~0 since both start t from the same Scotese snapshot); seeding
    //       t makes the two runs evolve to distinct, CO2-separated equilibria that the shifted t_eq
    //       then anchors. This is the working single-run CO2 sensitivity path.
    // ATHAD: mode 2 — direct sigma*T^4 radiative heating from the multi-layer solve.
    //
    // The inherited default was mode 5, Newtonian relaxation of t toward a target built
    // from the Scotese paleo-temperature curve. There IS no Scotese curve at 4.4 Ga: it
    // stops around 540 Ma. Modes 0, 1, 3 and 4 all lean on the same snapshot or on the
    // CO2-perturbation machinery calibrated to Earth's 280 ppm reference, so mode 2 is
    // the only one with a defensible meaning here — the radiation has to SET the profile
    // rather than nudge it toward a prescribed one.
    constexpr int    radiation_mode     = 2;               // mode 2: direct sigma*T^4 heating from MLR
    constexpr int    teq_refresh_stride = 20;              // option A: MLR re-solve cadence
    constexpr double omega_rad          = 0.05;            // option B: radiative heating (frac/iter toward RE)
    constexpr double omega_teq          = 0.20;            // mode 5: relaxation rate toward t_eq (frac/iter)
    constexpr double co2_ref_ppm        = 280.0;           // pre-industrial reference C0
    constexpr double co2_lambda         = 0.31;            // Planck (no-feedback) sensitivity [K/(W/m2)]
    // Deep (tropospheric-depth) CO2 perturbation shape (modes 3/4/5). The MLR CO2 response is
    // surface-trapped; imposing it only near the ground lets the strong t_eq relaxation aloft
    // (toward the UNperturbed Scotese profile) suppress the deep warming -> weak, shallow
    // sensitivity. Instead spread the SURFACE perturbation coherently through the troposphere
    // (uniform, optionally moist-adiabatically amplified toward the tropopause) then taper it to
    // zero across the tropopause, so t_eq carries the warming up the whole column.
    constexpr double co2_pert_ztrop     = 11000.0;         // uniform-deep up to here [m]
    constexpr double co2_pert_ztop      = 14000.0;         // perturbation tapered to 0 by here [m]
    constexpr double co2_pert_amp       = 1.0;             // amplification at tropopause (1 = uniform-deep)

    auto apply_co2_forcing = [&]() {                       // Planck-equivalent CO2 shift of t_eq
        if (co2_0 <= 0.0) return;
        const double dT_eq_nd = (co2_lambda * 5.35 * std::log(co2_0 / co2_ref_ppm)) / t_0;
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++)
                    t_eq.x[i][j][k] += dT_eq_nd;
    };

    // Option A helper: t_eq := MLR radiative equilibrium of the CURRENT field (+ CO2 forcing).
    // MLR OVERWRITES t, so t_eq doubles as the backup buffer (swap restores the dynamical t).
    auto refresh_radiative_teq = [&]() {
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++)
                    t_eq.x[i][j][k] = t.x[i][j][k];             // back up dynamical t
        MultiLayerRadiation(*this).run();                       // t := radiative equilibrium
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++) {                  // swap: restore t, set t_eq := RE
                    const double tmp = t.x[i][j][k];
                    t.x[i][j][k]     = t_eq.x[i][j][k];
                    t_eq.x[i][j][k]  = tmp;
                }
        // No separate CO2 forcing here: MLR now warms the surface with CO2 via its surface
        // energy balance, so adding the 5.35 shift would double-count. (Grey absolute stays
        // ~7 K cold-biased in this mode — mode 3 avoids that via the difference.)
    };

    // Mode 5 helper: strong Newtonian relaxation of the dynamical t toward t_eq (= Scotese/
    // observed baseline + the MLR CO2 perturbation, spread through the troposphere and refreshed
    // in-loop on the warming field by apply_co2_perturbation(false) for the water-vapour feedback).
    // REPLACES the near-inert in-RHS Held-Suarez term (k_a=1/4day enters as ~1e-8/iter,
    // never imposes t_eq); omega_teq per iter is dynamically competitive so the CO2 signal PERSISTS
    // to equilibrium AND the absolute climate stays anchored to the realistic baseline (no grey
    // cold bias, unlike mode 2). The realistic equator-pole gradient in t_eq preserves the mean
    // circulation driving; only transient eddies are damped (canonical Held-Suarez at proper
    // strength). t_new = (1-omega_teq)*t_old + omega_teq*t_eq.
    auto apply_teq_relaxation = [&]() {
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++)
                    t.x[i][j][k] = (1.0 - omega_teq) * t.x[i][j][k] + omega_teq * t_eq.x[i][j][k];
    };

    // Option B helper: nudge the dynamical t toward the MLR radiative-equilibrium field by
    // omega_rad (radiation as a direct heating/tendency). Own backup buffer — t_eq is busy
    // holding the Held-Suarez target here. t_new = (1-omega)*t_old + omega*RE.
    std::vector<double> t_backup;
    auto apply_radiative_heating = [&]() {
        if (t_backup.empty()) t_backup.assign((size_t)im * jm * km, 0.0);
        size_t idx = 0;
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++)
                    t_backup[idx++] = t.x[i][j][k];             // save dynamical t
        // ATM_SFC_COUPLE (default 0; MultiLayerRadiation.h sfc_couple_on): this call, and only this one,
        // integrates the ground with a heat capacity against the actual level-1 air.
        const bool sfc_cpl = MultiLayerRadiation::sfc_couple_on();
        MultiLayerRadiation::sfc_coupled_call() = sfc_cpl;
        MultiLayerRadiation(*this).run();                       // t := radiative equilibrium
        MultiLayerRadiation::sfc_coupled_call() = false;
        idx = 0;
        for (int i = 0; i < im; i++)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++) {                  // blend t toward RE by omega_rad
                    const double re = t.x[i][j][k];
                    t.x[i][j][k] = t_backup[idx++] * (1.0 - omega_rad) + re * omega_rad;
                }
        if (sfc_cpl) {
            // After the blend: the ground takes its integrated value, level 1 the flux it received.
            static bool told = false;
            if (!told) {
                told = true;
                std::cout << "      AGCM: ATM_SFC_COUPLE = 1: ground C dT/dt with the actual level-1 air, C = "
                          << MultiLayerRadiation::sfc_heatcap() << " J/m2/K, ACCEL = "
                          << MultiLayerRadiation::sfc_accel() << ", dt = " << dt * L_atm / u_0
                          << " s per iteration (dt L_atm/u_0)" << std::endl;
            }
            const std::vector<double>& Ts  = MultiLayerRadiation::sfc_Ts();
            const std::vector<double>& dT1 = MultiLayerRadiation::sfc_dT1();
            #pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++) {
                    t.x[0][j][k]  = Ts[(size_t)j * km + k] / t_0;
                    t.x[1][j][k] += dT1[(size_t)j * km + k] / t_0;
                }
        }
    };

    // Option (ii) helper: t_eq += MLR(current CO2) - MLR(reference 280 ppm). Two MLR solves on
    // the current field; MLR's grey absolute cold bias is identical in both and CANCELS, leaving
    // the physical CO2 warming (surface + profile) which is added to the observed t_eq baseline.
    // t and co2 are saved/restored around the two solves. Computed once at start (fixed CO2).
    // seed_prognostic (mode 4): in addition to shifting t_eq, also add the CO2 perturbation
    // directly to the prognostic t field, so the warming enters the DYNAMICAL temperature
    // immediately rather than having to be transmitted from t_eq by the (gentle) Held-Suarez
    // relaxation. Without this the CO2 signal never reaches t in a single run and a co2x1/co2x2
    // pair differences to ~0 (both runs start t from the identical Scotese snapshot).
    // Vertical weight for the deep perturbation: 1 through the troposphere (optionally amplified
    // toward the tropopause), linear taper to 0 across [ztrop, ztop]. Built once from the layer
    // heights (fixed grid). w_pert[0] == 1 so the surface diagnostic below is unaffected.
    std::vector<double> w_pert(im, 0.0);
    for (int i = 0; i < im; i++) {
        const double z = get_layer_height(i);
        w_pert[i] = (z <= co2_pert_ztrop)
            ? 1.0 + (co2_pert_amp - 1.0) * (z / co2_pert_ztrop)
            : (z <  co2_pert_ztop)
                ? co2_pert_amp * (co2_pert_ztop - z) / (co2_pert_ztop - co2_pert_ztrop)
                : 0.0;
    }
    // Pristine Scotese/observed baseline. apply_co2_perturbation rebuilds t_eq = t_eq_base + deep
    // perturbation from this each call (idempotent), so it can be re-run in-loop on the warming
    // field for the water-vapour feedback without accumulating.
    std::vector<double> t_eq_base((size_t)im * jm * km);
    { size_t idx = 0; for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++)
        t_eq_base[idx++] = t_eq.x[i][j][k]; }

    std::vector<double> t_save, mlr_hi, co2_save, dpert_surf, cloud_save, ice_save;
    auto apply_co2_perturbation = [&](bool seed_prognostic) {
        if (co2_0 <= 0.0) return;
        const size_t N = (size_t)im * jm * km;
        if (t_save.empty()) { t_save.assign(N, 0.0); mlr_hi.assign(N, 0.0); co2_save.assign(N, 0.0);
                              dpert_surf.assign((size_t)jm * km, 0.0);
                              cloud_save.assign(N, 0.0); ice_save.assign(N, 0.0); }
        // Compute the CO2 perturbation CLEAR-SKY: save then zero cloud/ice around the two MLR
        // solves so grey-opaque clouds don't LW-saturate and mask the CO2 marginal forcing (they
        // mask ~40-70% otherwise — a grey-radiation artifact, not a real cloud feedback). Cloud/ice
        // stay radiatively active for the absolute-radiation diagnostic and modes 1-2; only this
        // difference-based CO2 forcing is taken clear-sky. Restored in the final loop below.
        size_t idx = 0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) {
            t_save[idx] = t.x[i][j][k]; co2_save[idx] = co2.x[i][j][k];
            cloud_save[idx] = cloud.x[i][j][k]; ice_save[idx] = ice.x[i][j][k];
            cloud.x[i][j][k] = 0.0; ice.x[i][j][k] = 0.0;         // clear-sky for both solves
            idx++;
        }
        MultiLayerRadiation(*this).run();                         // t := MLR(current CO2, clear-sky)
        idx = 0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++)
            mlr_hi[idx++] = t.x[i][j][k];
        idx = 0;                                                  // co2.x is ppm-valued (not a ratio),
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) {
            t.x[i][j][k] = t_save[idx++]; co2.x[i][j][k] = co2_ref_ppm;   // so the reference field = 280 ppm directly
        }
        MultiLayerRadiation(*this).run();                         // t := MLR(reference CO2)
        idx = 0;
        double dsurf_sum = 0.0, dsurf_w = 0.0, dsurf_max = -1e30, dcol_sum = 0.0, dcol_w = 0.0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) {
            const double dpert_raw = mlr_hi[idx] - t.x[i][j][k];   // raw MLR CO2 response (surface-trapped)
            if (i == 0) dpert_surf[(size_t)j * km + k] = dpert_raw;// i is the outer loop -> surface filled first
            const double dpert = dpert_surf[(size_t)j * km + k] * w_pert[i]; // deep tropospheric profile
            const double dK = dpert * t_0;                         // perturbation in Kelvin
            t_eq.x[i][j][k] = t_eq_base[idx] + dpert;             // rebuild from pristine baseline (idempotent)
            const double w = cos((j / (double)(jm - 1) - 0.5) * M_PI);
            dcol_sum += w * dK; dcol_w += w;
            if (i == 0) { dsurf_sum += w * dK; dsurf_w += w; if (dK > dsurf_max) dsurf_max = dK; }
            // mode 4 seeds the prognostic t with the perturbation; mode 3 restores the Scotese baseline.
            t.x[i][j][k] = seed_prognostic ? (t_save[idx] + dpert) : t_save[idx];
            co2.x[i][j][k] = co2_save[idx];
            cloud.x[i][j][k] = cloud_save[idx]; ice.x[i][j][k] = ice_save[idx];   // restore clouds
            idx++;
        }
        std::cout << "      AGCM: [co2-perturb DIAG] t_eq shift vs 280ppm (co2_scale=" << co2_scale
                  << "): surface cos-lat mean = " << (dsurf_w > 0 ? dsurf_sum / dsurf_w : 0.0)
                  << " K, surface max = " << dsurf_max
                  << " K, whole-domain mean = " << (dcol_w > 0 ? dcol_sum / dcol_w : 0.0) << " K" << std::endl;
    };

    // Mode 4 DIAGNOSTIC refresh: re-solve MLR on the CURRENT field so the radiation/epsilon
    // arrays track the evolving climate instead of staying frozen at the start-of-run solve
    // (mode 4 seeds the CO2 perturbation into t once and otherwise never calls MLR in-loop, so
    // radiation.x never changed — e.g. identical at iter 100 and 300). MLR overwrites t with its
    // radiative-equilibrium field, so back t up and restore it afterwards: the dynamical t and the
    // already-seeded CO2 perturbation are untouched; only the diagnostic radiation.x/epsilon (and
    // the σT^4-consistent RE profile behind them) are refreshed against the actual current CO2.
    std::vector<double> t_diag_backup;
    auto refresh_radiation_diag = [&]() {
        if (t_diag_backup.empty()) t_diag_backup.assign((size_t)im * jm * km, 0.0);
        size_t idx = 0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++)
            t_diag_backup[idx++] = t.x[i][j][k];                 // save dynamical t
        MultiLayerRadiation(*this).run();                        // fills radiation.x/epsilon; overwrites t
        idx = 0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++)
            t.x[i][j][k] = t_diag_backup[idx++];                 // restore dynamical t (radiation.x kept)
    };

    // Mode-5 CLOUD radiation diagnostic. Mode 5 otherwise calls MLR only clear-sky (inside the CO2
    // perturbation), so radiation.x/epsilon never see the cloud/ice fields. This runs MLR twice on
    // the CURRENT field — clear-sky then cloudy — leaving radiation.x/epsilon CLOUDY (visible in the
    // output) and printing the cloud longwave effect = cos-lat-mean top-layer radiation clear minus
    // cloudy. Diagnostic only: cloud/ice and t are saved and restored, dynamics untouched.
    std::vector<double> cld_diag_save, ice_diag_save;
    auto cloud_radiation_diag = [&]() {
        const size_t N = (size_t)im * jm * km;
        if (t_diag_backup.empty()) t_diag_backup.assign(N, 0.0);
        if (cld_diag_save.empty()) { cld_diag_save.assign(N, 0.0); ice_diag_save.assign(N, 0.0); }
        size_t idx = 0;
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) {
            t_diag_backup[idx] = t.x[i][j][k];
            cld_diag_save[idx] = cloud.x[i][j][k]; ice_diag_save[idx] = ice.x[i][j][k];
            cloud.x[i][j][k] = 0.0; ice.x[i][j][k] = 0.0;        // clear-sky pass
            idx++;
        }
        MultiLayerRadiation(*this).run();
        double w_sum = 0.0, olr_clear = 0.0;
        for (int j = 0; j < jm; j++) { const double w = cos((j / (double)(jm - 1) - 0.5) * M_PI);
            w_sum += w * km;
            for (int k = 0; k < km; k++) olr_clear += w * radiation.x[im - 1][j][k]; }
        idx = 0;                                                 // restore t + clouds, cloudy pass
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++) {
            t.x[i][j][k] = t_diag_backup[idx];
            cloud.x[i][j][k] = cld_diag_save[idx]; ice.x[i][j][k] = ice_diag_save[idx];
            idx++;
        }
        MultiLayerRadiation(*this).run();                        // radiation.x/epsilon end CLOUDY (kept for output)
        double olr_cloudy = 0.0;
        for (int j = 0; j < jm; j++) { const double w = cos((j / (double)(jm - 1) - 0.5) * M_PI);
            for (int k = 0; k < km; k++) olr_cloudy += w * radiation.x[im - 1][j][k]; }
        idx = 0;                                                 // restore dynamical t (radiation.x kept cloudy)
        for (int i = 0; i < im; i++) for (int j = 0; j < jm; j++) for (int k = 0; k < km; k++)
            t.x[i][j][k] = t_diag_backup[idx++];
        std::cout << "      AGCM: [cloud-rad DIAG] cos-lat-mean top radiation: clear=" << olr_clear / w_sum
                  << " cloudy=" << olr_cloudy / w_sum << " W/m2  ->  cloud LW effect="
                  << (olr_clear - olr_cloudy) / w_sum << " W/m2" << std::endl;
    };

    if      (radiation_mode == 1) refresh_radiative_teq();       // A: MLR absolute -> t_eq
    else if (radiation_mode == 3) apply_co2_perturbation(false); // ii: Scotese t_eq + MLR CO2 perturbation
    else if (radiation_mode == 4) apply_co2_perturbation(true);  // ii+seed: also inject perturbation into t
    else if (radiation_mode == 5) apply_co2_perturbation(false); // 5: build t_eq = Scotese + CO2 perturbation
    else if (radiation_mode == 0) apply_co2_forcing();          // legacy: Scotese + 5.35 parametric forcing
    // mode 2: t_eq stays the Scotese snapshot; the in-loop MLR heating carries the radiation.
    std::cout << "      AGCM: radiation_mode=" << radiation_mode
              << " (0=legacy,1=MLR->t_eq,2=MLR->heat,3=Scotese+MLR-CO2-perturb,4=+seed-t,5=strong-relax-teq)  co2_0="
              << co2_0 << " kg/kg" << std::endl;

    // Restart shortcut: overwrite the just-built initial conditions with a saved 3D
    // state and resume from its total_iter_count (skips re-running the dry spin-up).
    const bool restarted = (restart_from_iter >= 0) && load_state(restart_from_iter, Ma);

    // On a successful restart, start the loop counter at the restart point so the
    // printed iter_n matches where the run actually resumed (not back at 1).
    const int iter_start = restarted ? restart_from_iter : 1;

    // ---- Convergence monitor (report-only) ----------------------------------------
    // Makes "is it equilibrated yet?" visible. Every conv_stride iters it samples two
    // slow, area+mass-weighted integral metrics — mean temperature (thermodynamics) and
    // mean kinetic energy (circulation) — and reports the relative drift of the LAST
    // conv_window samples' mean vs the PREVIOUS window's mean. Window-averaging cancels
    // the precipitation/limit-cycle wobble, so the drift is the SECULAR trend: the run is
    // equilibrated when BOTH metrics drift < conv_tol_pct per window. Circulation is
    // tracked alongside T because a run can look thermally settled while still spinning
    // down. Report-only (never auto-stops; nm is the hard ceiling); also logged to
    // output_path/convergence.csv. Cost: one grid reduction per conv_stride iters.
    // T convergence is gated on an ABSOLUTE K drift, not a percent of Kelvin: the mean sits
    // near 260 K, so the old 1 %-of-Kelvin test (~2.6 K/window) reported CONVERGED while the
    // circulation was still visibly evolving — i.e. the flag was effectively KE-only. KE
    // keeps the percent test (its zero IS physical, so a relative drift is meaningful there).
    // The percent T drift is still logged for continuity. Mirrors the hydro monitor.
    constexpr int    conv_stride  = 25;    // sample cadence [iters]
    constexpr int    conv_window  = 4;     // samples per window (-> 100-iter trailing window)
    constexpr double conv_tol_pct = 1.0;   // KE convergence threshold [% drift per window]
    constexpr double conv_tol_T_K = 0.01;  // T  convergence threshold [K drift per window]
    std::vector<double> conv_histT, conv_histKE;
    auto domain_mean_T = [&]() -> double {
        double sum = 0.0, wsum = 0.0;
        #pragma omp parallel for reduction(+:sum,wsum) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = cos((j/(double)(jm-1) - 0.5) * M_PI);
            for(int i = 0; i < im; i++){
                const double dz = (i < im-1) ? (get_layer_height(i+1) - get_layer_height(i)) : 0.0;
                const double wt = coslat * dz;
                for(int k = 0; k < km; k++){ sum += wt * t.x[i][j][k] * t_0; wsum += wt; }
            }
        }
        return (wsum > 0.0) ? sum / wsum : 0.0;                 // [K]
    };
    auto domain_mean_KE = [&]() -> double {
        double sum = 0.0, wsum = 0.0;
        #pragma omp parallel for reduction(+:sum,wsum) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = cos((j/(double)(jm-1) - 0.5) * M_PI);
            for(int i = 0; i < im; i++){
                const double dz = (i < im-1) ? (get_layer_height(i+1) - get_layer_height(i)) : 0.0;
                const double wt = coslat * dz;
                for(int k = 0; k < km; k++){
                    const double uu = u.x[i][j][k], vv = v.x[i][j][k], ww = w.x[i][j][k];
                    sum += wt * 0.5 * (uu*uu + vv*vv + ww*ww); wsum += wt;
                }
            }
        }
        return (wsum > 0.0) ? (sum / wsum) * (u_0 * u_0) : 0.0;  // [m2/s2] (velocities are /u_0)
    };
    // returns drift %/window (or -1.0 while still warming up, < 2 windows of samples);
    // abs_out receives the drift in the metric's own units (K for T, m2/s2 for KE).
    auto conv_drift = [&](std::vector<double>& hist, double metric, double& abs_out) -> double {
        hist.push_back(metric);
        const int n = (int)hist.size();
        if(n < 2*conv_window){ abs_out = -1.0; return -1.0; }
        double cur = 0.0, prev = 0.0;
        for(int i = n-conv_window;   i < n;             i++) cur  += hist[i];
        for(int i = n-2*conv_window; i < n-conv_window; i++) prev += hist[i];
        cur /= conv_window; prev /= conv_window;
        abs_out = std::fabs(cur - prev);
        return 100.0 * abs_out / std::max(1e-12, std::fabs(cur));
    };
    { std::ofstream cf(output_path + "/convergence.csv");         // (re)create with header
      if(cf) cf << "iter,mean_T_K,drift_T_pct,drift_T_K,mean_KE_m2s2,drift_KE_pct,converged\n"; }
    // --------------------------------------------------------------------------------

    for(iter_n = iter_start; iter_n <= nm; iter_n++){
        print_loop_3D_headings();
        groundProbe(*this, "start of iteration (from previous)", iter_n, nm);

        // Inviscid spin-up: zero diffusion for the first `inviscid_spinup_iters`
        // cumulative iterations, then ramp linearly to full over `inviscid_ramp_iters`.
        // total_iter_count is per-RHS-call and persists across time slices.
        total_iter_count++;
        if(inviscid_spinup_iters <= 0){
            inviscid_phase = false;
            diffusion_ramp = 1.0;
        } else if(total_iter_count <= inviscid_spinup_iters){
            inviscid_phase = true;
            diffusion_ramp = 0.0;
        } else {
            inviscid_phase = false;
            int over = total_iter_count - inviscid_spinup_iters;
            diffusion_ramp = (inviscid_ramp_iters > 0)
                ? std::min(1.0, static_cast<double>(over) / inviscid_ramp_iters)
                : 1.0;
        }
        dt = inviscid_phase ? dt_inviscid : dt_visc;

        // Buoyancy ramp: linearly from 0 at iter 0 to 1 at buoyancy_ramp_iters.
        // Spreads the build-up of the thermal driving force across many iters so the
        // multi-sweep Jacobi can converge p_dyn against the growing forcing instead
        // of falling behind and ringing.
        buoyancy_ramp = (buoyancy_ramp_iters > 0)
            ? std::min(1.0, static_cast<double>(total_iter_count) / buoyancy_ramp_iters)
            : 1.0;

        cout << "      AGCM: iter = " << total_iter_count
             << "  inviscid_phase = " << (inviscid_phase ? "true" : "false")
             << "  diffusion_ramp = " << std::fixed << std::setprecision(3) << diffusion_ramp
             << "  buoyancy_ramp = " << std::fixed << std::setprecision(3) << buoyancy_ramp
             << "  dt = " << std::scientific << std::setprecision(4) << dt
             << std::defaultfloat << endl;



        // Pressure-solve cadence. EXPERIMENT (2026-06-10, user hypothesis): widen the stride
        // 2→4 so p_dyn is held fixed for 3 of every 4 global iterations while the velocity
        // evolves under that frozen pressure-gradient force. Rationale: the residual coastal
        // p_dyn oscillation (visible at i=0 over h=1 cells: large +/− jumps between adjacent
        // coastal columns) looks like a 2Δt ping-pong between the projection and the velocity
        // update; subcycling the projection breaks that resonance and lets the velocity
        // components "come to rest" between solves, while leaving the emergent i=0 vortices
        // (which we want to keep) intact. Trade-off: divergence accumulates over the 3 frozen
        // steps and is cleaned only on the 4th — watch whether the Pamir runaway worsens.
        // NOTE (2026-06-09): re-enabling 20-sweep Jacobi here was TESTED and made things WORSE
        // — converging the Poisson more faithfully drove pgr at the Tian Shan column from −2.6
        // to −5.2 and pegged p_dyn at its −10 ceiling sooner, proving the PRESSURE faithfully
        // balances a pathological DIVERGENCE SOURCE (pgr→u→divergence→pgr), not the root cause.
        // Single sweep retained. See [[project-upper-velocity-secular-growth]].
        constexpr int pressure_stride = 4;   // was 2
        if(iter_n % pressure_stride == 0){
            PressureSolverAtm(*this).run();
            groundProbe(*this, "PressureSolverAtm", iter_n, nm);
        }



        // Two cadences during inviscid spin-up:
        //   moist_stride    — PressureSolverAtm, SaturationAdjustment, ice scheme,
        //                     MoistConvection, ThermoAtm, turbulence sources. Throttled
        //                     because (a) the moist/thermo sources feed back unbounded
        //                     in the undamped (diffusion_ramp=0) flow, and (b) the
        //                     pressure solver is a single Jacobi sweep whose target
        //                     balances the full body-force field — calling it every step
        //                     races p_dyn toward that (very large) balance value.
        //   momentum_stride — all BCs (radial/theta/phi extrapolation, scalar surface,
        //                     solid ground). Run every step during spin-up so the
        //                     topographic walls are re-enforced before each RK4 cycle —
        //                     this is what lets the flow "see" the mountains and form
        //                     lee/windward circulations.
        // In the viscous phase moist_stride collapses back to 2 (original behaviour).
        // momentum_stride is kept at 1 in BOTH phases: with stride 2 the solid-ground
        // wall BC was re-enforced only every other RK4 cycle, leaving a 2Δt computational
        // mode pinned at steep high-latitude coasts (Antarctic, ×2.5 via 1/sinθ at 68°S)
        // that grew to a near-surface NaN seed by ~iter 142. Re-enforcing the walls every
        // step (the existing, tested BCs) suppresses it; cost is BCs running 2× as often.
        int moist_stride    = inviscid_phase ? 10  : 2;
        int momentum_stride = 1;

        if(iter_n % moist_stride == 0){
/*
            // Multi-sweep Jacobi: the original single-sweep cadence (one sweep every
            // moist_stride iters) couldn't keep up with the divergence accumulated by
            // a fully-spun-up global circulation, letting p_dyn drift to ±750 hPa by
            // iter 120 and the simulation crash into the velocity caps by iter 300.
            // 20 sweeps per call (~10× the previous rate) actually converges the
            // Poisson before the next time step, so dpdr/dpdthe/dpdphi in the RHS
            // reflect the real pressure each iter.  Verbose only on the first sweep.
            {
//                constexpr int n_pressure_sweeps = 20;
                constexpr int n_pressure_sweeps = 2;
                PressureSolverAtm solver(*this);
                for(int s = 0; s < n_pressure_sweeps; s++){
                    solver.run(s == 0);
                }
            }
*/
            // Moist-physics gate: the implicit microphysics (SaturationAdjustment,
            // ice scheme, MoistConvection) is too stiff during the initial velocity
            // transient — a single tropical maritime column repeatedly drove q_c, q_i
            // and S_s into runaway. Delay activation until the circulation has formed
            // on a dry field; the moist physics then sees a stable advection pattern
            // it was designed for. 0 disables the gate (always on).
            const bool moist_phys_active = (moist_phys_start_iter <= 0)
                                        || (total_iter_count > moist_phys_start_iter);

            if(moist_phys_active){
                // Water budget either side of the moist physics, so the creation this
                // reports can be ATTRIBUTED: everything before this point is RK4 transport,
                // everything after it is condensation, the ice scheme and the limiters.
                ThermoAtm(*this).waterBudget(iter_n % diagnosticStride() == 0, "post-RK4");
                moistBudget(*this, "post-RK4", iter_n);

                if (rkMoistBase() && !ThermoAtm::prognosticT()) {       // ATM_RK_MOIST_BASE (1): t without the radiation's change
                    #pragma omp parallel for collapse(2) schedule(static)
                    for (int j = 0; j < jm; j++)
                        for (int k = 0; k < km; k++)
                            for (int i = i_topography[j][k] + 1; i < im; i++) t.x[i][j][k] = tn.x[i][j][k];
                }

                iceCensusFn(*this, "A0 entering moist block, pre SaturationAdjustment");
                cloudProbe(*this, "before SaturationAdjustment", iter_n, nm);
                SaturationAdjustment(*this).run();                      // based on the initial distribution, recomputation of the cloud water and cloud ice formation in case of saturated water vapour detected
                groundProbe(*this, "SaturationAdjustment", iter_n, nm);
                moistBudget(*this, "SaturationAdjustment", iter_n);

                // Sampled HERE as well as after the ice scheme, because this is the state the
                // ice gates actually see: the scheme reads c and q_Ice on the next line but one.
                // If the subsaturated cloud is already present at this point, SaturationAdjustment
                // is failing to clear it; if it appears only in the later census, the ice scheme
                // or MoistConvection is creating it.
                iceCensusFn(*this, "post SaturationAdjustment, pre ice scheme");
                // Temperature 2Δt de-checkerboard. c/cloud/ice receive the same stride-2 moist
                // forcing AND damp_wiggles and stay stable; t got the forcing but NO damping —
                // the only prognostic without it — letting an undamped 2Δt computational mode
                // at the steep Pamir surface (t[0] sampled by densities() on its diverging odd
                // branch) run away to 53 K and crash the barometric formula. Mirror the scalar
                // treatment on t to close the asymmetry. See [[project_upper_velocity_secular_growth]].
                damp_wiggles_t(t, i_topography);   // ATM_T_DAMP_GROUND: the ground row is not in the vertical pass
                groundProbe(*this, "damp_wiggles_t (moist block)", iter_n, nm);
                moistBudget(*this, "damp_wiggles_t", iter_n);
                dampMoist(ice,   p_stat, i_topography, false, "ice");   // ATM_MOIST_SMOOTH (see the helper)
                moistBudget(*this, "smoothing of ice", iter_n);
                dampMoist(c,     p_stat, i_topography, true,  "c");     // and ATM_C_DAMP_GROUND
                moistBudget(*this, "smoothing of c + ground row", iter_n);
                dampMoist(cloud, p_stat, i_topography, false, "cloud");
                moistBudget(*this, "smoothing of cloud", iter_n);

                cloudProbe(*this, "damp_wiggles c, cloud, ice", iter_n, nm);

                iceCensusFn(*this, "A1 post damp_wiggles, pre ice scheme");
                switch(CategoryIceScheme){                              // rain, snow graupel and precipitation production and reduction
                    case -1: cout << endl << endl << endl               // no CategoryIceScheme used
                        << "  no CategoryIceScheme used" << endl;
                        break;
                    case 0: ZeroCatIceScheme(*this).run();              // development of rain and snow fall, water vapour and cloud water
                        break;
                    case 1: OneCatIceScheme(*this).run();               // development of rain and snow fall, water vapour, cloud water and ice
                        break;
                    case 2: TwoCatIceScheme(*this).run();               // development of rain and snow fall, water vapour, cloud water and ice
                        break;
                    case 3: ThreeCatIceScheme(*this).run();             // development of rain and snow fall, water vapour, cloud water, ice and graupel
                        break;
                }

                iceCensusFn(*this, "A2 post ice scheme, pre MoistConvection");
                groundProbe(*this, "ice scheme", iter_n, nm);
                moistBudget(*this, "ice scheme", iter_n);
                AtomUtils::damp_wiggles(P_rain, &i_topography, true, true, true);
                AtomUtils::damp_wiggles(P_snow, &i_topography, true, true, true);

                convectionStep(*this, iter_n);                          // ATM_CONV_SCHEME: moist adjustment (default) or Tiedtke
                groundProbe(*this, "convectionStep", iter_n, nm);
                moistBudget(*this, "convectionStep", iter_n);

                AtomUtils::damp_wiggles(P_conv, &i_topography, true, true, true);
                AtomUtils::damp_wiggles(E_u,    &i_topography, true, true, true);
                AtomUtils::damp_wiggles(M_u,    &i_topography, true, true, true);
                AtomUtils::damp_wiggles(q_v_u,  &i_topography, true, true, true);
                AtomUtils::damp_wiggles(q_c_u,  &i_topography, true, true, true);
                AtomUtils::damp_wiggles(E_d,    &i_topography, true, true, true);
                AtomUtils::damp_wiggles(M_d,    &i_topography, true, true, true);
                AtomUtils::damp_wiggles(q_v_d,  &i_topography, true, true, true);
                // The convective tendencies fed straight into rhs_t/rhs_v/rhs_w
                // (coeff_MC_*·MC in RHS_Atm) enter spatially rough over steep orography;
                // smooth them like the other MC fields so the momentum/heat source does
                // not inject a jagged divergence the pressure solver amplifies (Andes seed).
                AtomUtils::damp_wiggles(MC_t,   &i_topography, true, true, true);
                AtomUtils::damp_wiggles(MC_v,   &i_topography, true, true, true);
                AtomUtils::damp_wiggles(MC_w,   &i_topography, true, true, true);

                UtilsAtm(*this).precipitationSum();

                // ATM_PRECIP_BUDGET=1 — A LOCAL RAIN-RATE SCALE THAT NEEDS NO EQUILIBRIUM.
                //
                // P = E is a STEADY-STATE identity and these models are nowhere near it:
                // ATHAD_COND holds 160 m of precipitable water, which takes 620 days to drain
                // at the shipped rate against runs worth minutes (item 47's timescale). So
                // P >> E is what a spin-up should look like and is not by itself a defect.
                //
                // This is the local test instead, per column and instantaneous. Precipitation
                // cannot exceed what actually condensed:
                //
                //     C = SUM_i rho_i * S_c_c_i * dz_i      [kg/(m2 s)]   condensation supply
                //     P = P_rain[0] + P_snow[0] + P_graupel[0]            surface flux
                //
                // READ THE GLOBAL RATIO, NOT THE PER-COLUMN ONE. This diagnostic was written
                // with the claim that P/C <= 1 is "required by mass conservation alone". THAT
                // IS WRONG, in two independent ways, and the per-column figures below must not
                // be read as evidence of water creation:
                //
                //   - CONDENSATE ADVECTS. cloud, rain and ice are transported fields, so a
                //     column may legitimately rain more than it condensed by importing
                //     condensate from its neighbours. The bound holds for the domain, not for
                //     a column.
                //   - THE MEAN OF RATIOS IS NOT THE RATIO OF MEANS. Columns with a tiny C and
                //     a capped P give enormous ratios and dominate the average. Measured in
                //     ATHAD_COND: per-column mean P/C = 15.7 and max 154, while the GLOBAL
                //     ratio is 0.577. The first two numbers are an artefact of the statistic.
                //
                // So n_over below is reported for shape, not as a verdict. The sound number is
                // the global P/C, which is a precipitation EFFICIENCY: what fraction of the
                // water taken out of the vapour reaches the ground.
                //
                // WHAT IT MEASURED, and it points the opposite way from the estimate that
                // prompted it. Global P/C = 0.577, i.e. 58 % efficiency — high but not
                // unphysical. Mean condensation is 5.20e-3 kg/(m2 s) = 449 mm/d against a
                // P_max_flux of 259.2, so THE CAP SITS AT 58 % OF THE LOCALLY SUPPORTED RATE:
                // binding, but within a factor of two rather than orders below. An earlier
                // estimate putting autoconversion at 976x the cap took MAX cloud water,
                // 49 g/kg, over 5 km at rho 30 and treated a local peak as typical; the
                // column-integrated condensation says otherwise. On this evidence c_c_au and
                // c_ac are producing about what condensation supports and are NOT indicted.
                //
                // What the scale does indict is that condensation is 449 mm/d against an
                // evaporation of 17.2 — 26x — which is the 160 m reservoir draining, i.e.
                // spin-up, not microphysics.
                //
                // Placed BEFORE the S_max cap below deliberately, so both sides are what the
                // ice scheme actually produced rather than what the clamp left of it.
                // Print-only, default off; it reads fields and writes none.
                {
                    static const bool precip_budget = [](){
                        const char* e = getenv("ATM_PRECIP_BUDGET"); return e && atoi(e) != 0; }();
                    if(precip_budget){
                        double r_min = 1.0e30, r_max = 0.0, r_sum = 0.0;
                        double C_sum = 0.0, P_sum = 0.0;
                        long long n = 0, n_over = 0;
                        #pragma omp parallel for collapse(2) schedule(static) \
                                reduction(min:r_min) reduction(max:r_max) \
                                reduction(+:r_sum,C_sum,P_sum,n,n_over)
                        for(int j = 0; j < jm; j++){
                            for(int k = 0; k < km; k++){
                                double C = 0.0;
                                for(int i = 1; i < im; i++){
                                    const double dz = get_layer_height(i) - get_layer_height(i-1);
                                    // S_c_c is vapour -> cloud, positive for condensation
                                    // (S_v = -S_c_c + ...). Evaporation is a separate term and
                                    // is deliberately not netted here: the bound is on what was
                                    // condensed, not on the net.
                                    const double s = S_c_c.x[i][j][k];
                                    if(s > 0.0) C += r_humid.x[i][j][k] * s * dz;
                                }
                                const double P = P_rain.x[0][j][k] + P_snow.x[0][j][k]
                                               + P_graupel.x[0][j][k];
                                if(C > 1.0e-30 && P > 0.0){
                                    const double r = P / C;
                                    r_min = std::min(r_min, r);
                                    r_max = std::max(r_max, r);
                                    r_sum += r; n++;
                                    if(r > 1.0) n_over++;
                                }
                                C_sum += C; P_sum += P;
                            }
                        }
                        cout << "      AGCM: precip budget — P/C over " << n << " raining columns:"
                             << "  min " << std::scientific << std::setprecision(3) << r_min
                             << "  mean " << (n ? r_sum/(double)n : 0.0)
                             << "  max " << r_max << endl;
                        cout << "            " << n_over << " of " << n
                             << " columns with P/C > 1 (shape only — see comment);  GLOBAL P/C = "
                             << (C_sum > 0.0 ? P_sum/C_sum : 0.0)
                             << "   (C " << C_sum << ", P " << P_sum << " kg/(m2 s) summed)"
                             << std::defaultfloat << endl;
                    }
                }

                iceCensusFn(*this, "post ice scheme + MoistConvection");

                // Physical caps on the microphysics source terms.
                // The ice-scheme S-terms feed rhs_t (latent heat: S_c,S_r,S_i,S_s,S_g)
                // and rhs_c (moisture: S_v) UNCAPPED. They depend on c/cloud/ice, so
                // c,cloud,ice ↔ S_* ↔ rhs_t/rhs_c is a closed loop. Over the steep Andes
                // (≈50°S, 1/sin²θ-amplified orographic ascent) the condensation↔latent-
                // heat↔ascent feedback drives them to ~1e260 by iter ~309 — the leg of
                // the moist runaway the MoistConvection caps (rhsForcing) don't cover.
                // Capping S_* bounds rhs_{c,cloud,ice,t}, hence c/cloud/ice, hence S_*
                // next call. Healthy |S| ≲ 1e-4 (kg/kg)/s (e.g. S_c_c, S_s diagnostics),
                // so 1e-3 is ~10× headroom and clips only the runaway. NaN/Inf→0 via the
                // bit-level is_finite_safe (std::min/max are unreliable under -ffast-math).
                {
                    constexpr double S_max = 1.0e-3;                     // [(kg/kg)/s]

                    // ATM_CAP_CENSUS=1 — WHICH cells does this cap actually clip?
                    //
                    // The comment above justifies S_max by "the steep Andes (~50S,
                    // 1/sin^2(theta)-amplified orographic ascent)". Invariant 1 says this family
                    // has NO topography — is_land() is false at every point — so the orographic
                    // half of that mechanism cannot occur here. The 1/sin^2(theta) half still
                    // can: it diverges at the poles, which is where every capped extremum was
                    // reported (90N 0E, all four of S_v/S_r/S_s/S_g, in BOTH forks).
                    //
                    // So there are two competing readings and they call for opposite repairs:
                    //   (a) the rates are genuinely too large everywhere — Earth microphysics
                    //       constants on a 33-40x denser atmosphere with up to 49x the cloud
                    //       water — and the constants need density scaling;
                    //   (b) the cap is catching a POLAR GRID SINGULARITY, a coordinate artefact
                    //       of 1/sin^2(theta) as sin(theta) -> 0, and the constants are innocent.
                    //
                    // A max and its location cannot separate these; a census can. This counts
                    // clipped cells by |latitude| band. Print-only, default off, and it touches
                    // no field — it cannot change a result.
                    static const bool cap_census = [](){
                        const char* e = getenv("ATM_CAP_CENSUS"); return e && atoi(e) != 0; }();

                    long long clipped[4] = {0,0,0,0};   // |lat| >=85, 60-85, 30-60, <30
                    long long total_cells = 0;

                    auto cap_S = [&](Array& S){
                        long long c0=0, c1=0, c2=0, c3=0, tot=0;
                        #pragma omp parallel for collapse(2) schedule(static) \
                                reduction(+:c0,c1,c2,c3,tot)
                        for(int i = 0; i < im; i++){
                            for(int j = 0; j < jm; j++){
                                for(int k = 0; k < km; k++){
                                    double v = S.x[i][j][k];
                                    bool hit = false;
                                    if(!AtomUtils::is_finite_safe(v)){ S.x[i][j][k] = 0.0; hit = true; }
                                    else if(v >  S_max){ S.x[i][j][k] =  S_max; hit = true; }
                                    else if(v < -S_max){ S.x[i][j][k] = -S_max; hit = true; }
                                    if(cap_census){
                                        tot++;
                                        if(hit){
                                            // j runs 0 (90N) .. jm-1 (90S), so |lat| = |90 - j*180/(jm-1)|
                                            const double lat = 90.0 - j * 180.0 / (double)(jm - 1);
                                            const double a = std::fabs(lat);
                                            if(a >= 85.0)      c0++;
                                            else if(a >= 60.0) c1++;
                                            else if(a >= 30.0) c2++;
                                            else               c3++;
                                        }
                                    }
                                }
                            }
                        }
                        clipped[0]+=c0; clipped[1]+=c1; clipped[2]+=c2; clipped[3]+=c3;
                        total_cells += tot;
                    };
                    cap_S(S_v); cap_S(S_c); cap_S(S_i); cap_S(S_r);
                    cap_S(S_s); cap_S(S_g); cap_S(S_c_c);

                    if(cap_census){
                        const long long tot_clip = clipped[0]+clipped[1]+clipped[2]+clipped[3];
                        // Cells per band, so a count can be read against how much sky the band is.
                        long long band_cells[4] = {0,0,0,0};
                        for(int j = 0; j < jm; j++){
                            const double a = std::fabs(90.0 - j * 180.0 / (double)(jm - 1));
                            const int b = (a >= 85.0) ? 0 : (a >= 60.0) ? 1 : (a >= 30.0) ? 2 : 3;
                            band_cells[b] += (long long)im * km * 7;   // 7 arrays
                        }
                        cout << "      AGCM: S_max census — " << tot_clip << " of " << total_cells
                             << " clipped (" << std::fixed << std::setprecision(4)
                             << (total_cells ? 100.0*tot_clip/total_cells : 0.0) << " %)" << endl;
                        const char* nm[4] = {"|lat|>=85", "60-85   ", "30-60   ", "<30     "};
                        for(int b = 0; b < 4; b++)
                            cout << "            " << nm[b] << " : " << clipped[b]
                                 << " of " << band_cells[b] << "  ("
                                 << std::setprecision(4)
                                 << (band_cells[b] ? 100.0*clipped[b]/band_cells[b] : 0.0)
                                 << " % of band)" << endl;
                        cout << std::defaultfloat;
                    }
                }

                // Microphysics state clamp.  ThermoAtm::densities computes
                // r_humid = scale·p_i / ((1 + 0.608·c − cloud − ice)·t_u);
                // if cloud + ice exceeds ~1 the denominator factor flips sign and
                // r_humid goes negative, inverting -∇p/ρ in the momentum equations
                // and producing the iter-356 NaN cascade at 62°N (Cook Inlet).
                // RK4 central-difference advection of a sharp surface cloud peak
                // also drives undershoots (negative cloud) at i=5,6 in the same
                // column.  Defensive clamp: c, cloud, ice ≥ 0 and cloud+ice ≤
                // CLOUD_ICE_MAX, applied EVERY moist iter before densities reads
                // them.  See [[project-cloud-runaway-cook-inlet]].
                {
                    // Same parameter as SaturationAdjustment's per-species cap, so the
                    // two cannot drift apart. This one bounds the SUM and is the binding
                    // one. See param.py (cloud_cap): on ATHAD it is not a backstop, it is
                    // setting the condensate.
                    const double CLOUD_ICE_MAX = cloud_cap;                 // [kg/kg]
                    #pragma omp parallel for collapse(2) schedule(static)
                    for (int i = 0; i < im; i++) {
                        for (int j = 0; j < jm; j++) {
                            for (int k = 0; k < km; k++) {
                                double cv  = c.x[i][j][k];
                                double cld = cloud.x[i][j][k];
                                double ic  = ice.x[i][j][k];
                                if (!AtomUtils::is_finite_safe(cv))  cv  = 0.0;
                                if (!AtomUtils::is_finite_safe(cld)) cld = 0.0;
                                if (!AtomUtils::is_finite_safe(ic))  ic  = 0.0;
                                if (cv  < 0.0) cv  = 0.0;
                                if (cld < 0.0) cld = 0.0;
                                if (ic  < 0.0) ic  = 0.0;
                                // ATHAD: water vapour's physical CEILING, enforced here
                                // because this is the last thing to touch c before
                                // densities() and the diagnostics read it. The three mass
                                // fractions sum to one and the background is the remainder
                                // 1 - c - co2, so c > 1 - co2 is a negative background mass.
                                // UtilsAtm::valueLimitationAtm carries the same bound but is
                                // commented out at both of its call sites, and the sub-cloud
                                // band was sitting at c = 1.0000 against co2 = 0.2053 — a
                                // composition summing to 1.21, invisible because
                                // AtmMixture::split() renormalises defensively and only the
                                // gas constant, pinned at 415.1, showed it. On Earth water is
                                // ~1 % of the mass, so 1 and 1 - co2 are the same number.
                                const double cv_max = std::max(0.0, 1.0 - co2.x[i][j][k]);
                                if (cv > cv_max) cv = cv_max;
                                const double sum = cld + ic;
                                if (sum > CLOUD_ICE_MAX) {
                                    const double scale = CLOUD_ICE_MAX / sum;
                                    cld *= scale;
                                    ic  *= scale;
                                }
                                c.x[i][j][k]     = cv;
                                cloud.x[i][j][k] = cld;
                                ice.x[i][j][k]   = ic;
                            }
                        }
                    }
                }
                iceCensusFn(*this, "B1 leaving moist block, post cloud_cap clamp");
                groundProbe(*this, "rest of moist block", iter_n, nm);
                moistBudget(*this, "rest (cloud_cap clamp)", iter_n);
            }  // moist_phys_active

            // ATHAD: water vapour's physical CEILING, enforced EVERY iteration.
            //
            // The three mass fractions sum to one and the background is carried as the
            // remainder 1 - c - co2, so c > 1 - co2 is a negative background mass.
            // AtmMixture::split() renormalises defensively, so the violation never showed
            // as a crash — only as a gas constant pinned at 415.1 instead of moving with
            // the composition, while the sub-cloud band sat at c = 1.0000 against
            // co2 = 0.2053, a composition summing to 1.21.
            //
            // It lives here, outside the moist-physics block, because that block runs only
            // on moist iterations while the RK4 transport of c runs on every one, and
            // UtilsAtm::valueLimitationAtm — which carries the same bound, at the wrong
            // ceiling of 1 — is commented out at both of its call sites. On Earth water is
            // ~1 % of the mass and CO2 is ppm, so 1 and 1 - co2 are the same number.
            {
                long   n_ceiling = 0;
                double q_clipped = 0.0;      // mass-weighted water deleted this iteration
                double w_air     = 0.0;
                #pragma omp parallel for collapse(2) schedule(static) \
                        reduction(+:n_ceiling,q_clipped,w_air)
                for (int i = 0; i < im; i++)
                    for (int j = 0; j < jm; j++)
                        for (int k = 0; k < km; k++) {
                            if (c.x[i][j][k] < 0.0) c.x[i][j][k] = 0.0;
                            const double dp_Pa = (i < im - 1)
                                ? (p_stat.x[i][j][k] - p_stat.x[i+1][j][k]) * 100.0
                                :  p_stat.x[i][j][k] * 100.0;
                            const double u_air = (dp_Pa > 0.0) ? dp_Pa / g : 0.0;
                            w_air += u_air;
                            const double c_ceiling = std::max(0.0, 1.0 - co2.x[i][j][k]);
                            if (c.x[i][j][k] > c_ceiling) {
                                q_clipped += (c.x[i][j][k] - c_ceiling) * u_air;
                                c.x[i][j][k] = c_ceiling;
                                n_ceiling++;
                            }
                        }
                if (w_air > 0.0) m_q_h2o_clipped += q_clipped / w_air;
                // A ceiling that keeps biting is a signal, not a solution: water is pumped
                // down out of the one condensing level by sedimentation and evaporates into
                // the superheated band below with no return path, so c there grows until
                // something stops it. Do not trust a run where this count stays large.
                if (n_ceiling > 0 && iter_n % diagnosticStride() == 0)
                    cout << "      AGCM: water-vapour ceiling c = 1 - co2 hit in "
                         << n_ceiling << " cells" << endl;
            }

            // ATHAD: CO2 is PROGNOSTIC and is no longer re-imposed here.
            //
            // What was here: ThermoAtm::co2Atmosphere(), which fills the whole field with
            // the uniform co2_0*co2_scale. Calling it inside the time loop overwrote the
            // transported field every iteration — rhs_co2 is built by RHS_Atm_Turb and
            // carried through all four RK4 stages, and every bit of it was discarded — so
            // the CO2 in the output was exactly constant (min = max = 0.205300 in every
            // cell) and the "prognostic CO2" of CLAUDE.md was diagnostic. It now runs at
            // initialisation only: the field starts well mixed, which is what a
            // non-condensable gas below the homopause should be, and is then transported.
            //
            // co2Column() takes over the call site. It fills co2_total (the column CO2 mass
            // path, previously declared and never written) and reports the drift of the
            // global mass-weighted mean q_CO2 — a conserved quantity here, since the model
            // has no CO2 source or sink, so any drift is transport error.
            ThermoAtm(*this).co2Column(iter_n % diagnosticStride() == 0);
            ThermoAtm(*this).waterBudget(iter_n % diagnosticStride() == 0, "post-moist");
            if(MoistBudget::on() && (moist_phys_start_iter <= 0 || total_iter_count > moist_phys_start_iter)) moistBudget(*this, "post-moist", iter_n);
            // ATM_PROGNOSTIC_T=1 (default 0, ported from ATHAD 2026-11-26): the temperature is no longer
            // prescribed by densities(), so the convective adjustment (dry; ATM_CONV_ADJ_MOIST=1 saturated
            // where saturated) restores the lapse rate first. Not called at all without the knob.
            if (ThermoAtm::prognosticT()) {
                static bool announced = false;
                if (!announced) { announced = true;
                    std::cout << "      AGCM: ATM_PROGNOSTIC_T = 1: temperature prognostic above the ground; "
                                 "ConvectiveAdjustment holds the lapse rate" << std::endl; }
                ConvectiveAdjustment(*this).run();
            groundProbe(*this, "ConvectiveAdjustment", iter_n, nm);
            }
            ThermoAtm(*this).densities(false, true);
            groundProbe(*this, "densities", iter_n, nm);
            if (rkMoistBase() && (moist_phys_start_iter <= 0 || total_iter_count > moist_phys_start_iter)) {
                #pragma omp parallel for collapse(2) schedule(static)   // ATM_RK_MOIST_BASE (2): RK4 starts from this state
                for (int j = 0; j < jm; j++)
                    for (int k = 0; k < km; k++)
                        for (int i = i_topography[j][k] + 1; i < im - 1; i++) {
                            tn.x[i][j][k]     = t.x[i][j][k];
                            cn.x[i][j][k]     = c.x[i][j][k];
                            cloudn.x[i][j][k] = cloud.x[i][j][k];
                            icen.x[i][j][k]   = ice.x[i][j][k];
                            grn.x[i][j][k]    = gr.x[i][j][k];
                        }
            }
            ThermoAtm(*this).forces();
            ThermoAtm(*this).standAtm_DewPoint_HumidRel();              // International Standard Atmosphere temperature profile, dew point temperature, relative humidity profile
            static const bool water_probe = [](){ const char* e = getenv("ATM_WATER_PROBE"); return e && atoi(e) != 0; }();
            const bool water_print = water_probe && iter_n % diagnosticStride() == 0;
            if(water_print) ThermoAtm(*this).waterBudget(true, "loop, before waterVapourEvaporation");
            ThermoAtm(*this).waterVapourEvaporation();                  // correction of surface water vapour by evaporation
            if(water_print) ThermoAtm(*this).waterBudget(true, "loop, after waterVapourEvaporation");
            ThermoAtm(*this).latentSensibleHeat();                      // latent and sensible heat
            ThermoAtm(*this).vegetationLand();                          // vegetation on land
            groundProbe(*this, "forces .. vegetationLand", iter_n, nm);

            if(turb_model != "laminar" && !inviscid_phase) {
                TurbulenceAtm(*this).run();                             // update turbulence sources (skipped in laminar mode / inviscid spin-up)

                AtomUtils::damp_wiggles(tke,        &i_topography, true, true, true);
                AtomUtils::damp_wiggles(dis,        &i_topography, true, true, true);
                AtomUtils::damp_wiggles(nue,        &i_topography, true, true, true);
                AtomUtils::damp_wiggles(prod,       &i_topography, true, true, true);
                AtomUtils::damp_wiggles(tke_source, &i_topography, true, true, true);
                AtomUtils::damp_wiggles(dis_source, &i_topography, true, true, true);
            }

//            UtilsAtm(*this).valueLimitationAtm();                       // value limitation prevents local formation of NANs
        }  // iter_n % moist_stride == 0

        if(iter_n % momentum_stride == 0){
            BC_Atm(*this).bcRadius();                                   // extrapolation in i-direction alomg grid boundaries
            groundProbe(*this, "bcRadius", iter_n, nm);
            if(turb_model != "laminar") TurbulenceAtm(*this).apply_wall_bc();  // reassert ω_wall at i=0 after bcRadius cubic extrapolation
            BC_Atm(*this).bcTheta();                                    // extrapolation in j-direction alomg grid boundaries
            groundProbe(*this, "bcTheta", iter_n, nm);
            BC_Atm(*this).bcPhi();                                      // extrapolation in k-direction alomg grid boundaries
            groundProbe(*this, "bcPhi", iter_n, nm);

            BC_Atm(*this).bcScalarSurfSur();                            // scalar variable at surfaces extrapolated by von Neumann
            groundProbe(*this, "bcScalarSurfSur", iter_n, nm);
            BC_Atm(*this).bcSolidGround();                              // values inside mountains
            groundProbe(*this, "bcSolidGround", iter_n, nm);

            // ATHAD: text diagnostics on their own cadence — every 10 iterations for a
            // short run, every 100 for a long one. The equatorial profile shows the
            // column structure; the level summary answers whether ANY column has gone
            // non-physical, which a single profile cannot.
            if(iter_n % diagnosticStride() == 0){
                ThermoAtm probe(*this);
                std::string tag = "iter " + std::to_string(iter_n);
                probe.printColumnProfile((jm - 1) / 2, ("equator, " + tag).c_str());
                probe.printLevelSummary(tag.c_str());
                probe.printPlanetaryBalance(tag.c_str());
            }

            if(iter_n % checkpoint == 0){
                // Psi is FILLED by write_meridional_streamfunction and READ by
                // print_min_max_atm, so the fill goes first. Ported with ATHAD's item 2:
                // with the old order the printed Psi extrema were one checkpoint stale and
                // the Psi FIELD was identically zero at the first checkpoint — which is
                // exactly what the field port measured here before this swap (max Psi =
                // min Psi = 0.000000 at iteration 20). The CSV was always correct; only the
                // printed extrema and the 3D field were behind.
                write_meridional_streamfunction(iter_n);   // Hadley/Ferrel cell strength (zonal-mean v + Ψ) per vtk checkpoint
                iceCensusFn(*this, "B2 at the diagnostic print");
                print_min_max_atm();
                UtilsAtm(*this).writeFile(bathymetry_name, output_path, false);
                cout << endl << "      AGCM: write_file in run_3D_loop atm ......................." << endl;
            }
        }  // iter_n % momentum_stride == 0

        // ---- zonal-mean v momentum budget: snapshot vbar before RK4, then difference
        // it across each step (RK4 physics, polar filter, orographic Shapiro, radial
        // Shapiro) to attribute the Hadley/Ferrel spin-down. Checkpoint iters only.
        const bool do_vbudget = (iter_n % checkpoint == 0);
        std::vector<std::vector<double> > vb_dyn, vb_polar, vb_orog, vb_radial, vb_stage, vb_prev;
        auto vb_diff = [&](std::vector<std::vector<double> >& dst){
            zonal_mean_v(vb_stage);
            for(int i = 0; i < im; i++)
                for(int j = 0; j < jm; j++){ dst[i][j] = vb_stage[i][j] - vb_prev[i][j]; vb_prev[i][j] = vb_stage[i][j]; }
        };
        // Parallel ZONAL-wind (w) budget — same per-stage differencing, for the trades/Walker.
        std::vector<std::vector<double> > wb_dyn, wb_polar, wb_orog, wb_radial, wb_stage, wb_prev;
        auto wb_diff = [&](std::vector<std::vector<double> >& dst){
            zonal_mean_w(wb_stage);
            for(int i = 0; i < im; i++)
                for(int j = 0; j < jm; j++){ dst[i][j] = wb_stage[i][j] - wb_prev[i][j]; wb_prev[i][j] = wb_stage[i][j]; }
        };
        if(do_vbudget){
            vb_stage.assign(im, std::vector<double>(jm, 0.0));
            vb_prev .assign(im, std::vector<double>(jm, 0.0));
            vb_dyn  .assign(im, std::vector<double>(jm, 0.0));
            vb_polar.assign(im, std::vector<double>(jm, 0.0));
            vb_orog .assign(im, std::vector<double>(jm, 0.0));
            vb_radial.assign(im, std::vector<double>(jm, 0.0));
            zonal_mean_v(vb_prev);   // vbar before RK4
            wb_stage.assign(im, std::vector<double>(jm, 0.0));
            wb_prev .assign(im, std::vector<double>(jm, 0.0));
            wb_dyn  .assign(im, std::vector<double>(jm, 0.0));
            wb_polar.assign(im, std::vector<double>(jm, 0.0));
            wb_orog .assign(im, std::vector<double>(jm, 0.0));
            wb_radial.assign(im, std::vector<double>(jm, 0.0));
            zonal_mean_w(wb_prev);   // wbar before RK4
        }

        // ubud_* is read by the ParaView/Results block at the TOP of a checkpoint iteration,
        // which runs before this RK4 — so capturing only on checkpoint iterations would leave
        // the written field one whole checkpoint interval stale (ATHAD item 2: identically
        // zero at the first checkpoint). Capturing on the PRE-checkpoint iteration as well
        // makes what the vtk carries one iteration old instead. vbudget/wbudget deliberately
        // keep the checkpoint-only condition: their CSV is written after this RK4, so it is
        // already current.
        ubudget_capture = do_vbudget || ((iter_n + 1) % checkpoint == 0);
        vbudget_capture = do_vbudget;     // have rhs_v store its per-term split this RK4 (turbulent path)
        wbudget_capture = do_vbudget;     // have rhs_w store its per-term split this RK4 (turbulent path)
        // Single dynamical core (2026-07-08): the turbulent RHS reduces to LAMINAR when
        // use_turbulence_model is false (molecular diffusion, zeroed turbulence) and to EULER
        // when diffusion_ramp=0 (inviscid spin-up). The former separate laminar
        // solveRungeKutta_Atmosphere / RHS_Atm.cpp path was dropped — inviscid is now an
        // independent switch (diffusion_ramp), decoupled from the turbulence selection.
        solveRungeKutta_Atmosphere_Turb();
        groundProbe(*this, "RK4", iter_n, nm);
        ubudget_capture = false;
        vbudget_capture = false;
        wbudget_capture = false;
        if(do_vbudget){ vb_diff(vb_dyn); wb_diff(wb_dyn); }   // RK4 net (PGF+Coriolis+advection+diffusion+drag+MC)

        // Polar zonal (φ) filter — root-cause stabiliser for the high-latitude blow-up.
        // Near the poles the zonal cell width rm·sinθ·dφ → 0, so the explicit zonal CFL
        // diverges and short φ-waves in u,v,w explode within a single RK4 step (the clamp
        // in bcSolidGround only bounds RK4 inputs, never the in-step growth). This damps
        // those short zonal wavelengths with a latitude-dependent pass count; runs every
        // iteration on the freshly-solved field, and the filtered values flow into
        // un,vn,wn via storeIntermediateData3D below.
        // start=30°, gain=3 strengthens the high-mid-latitude band (≈45–67°) where the
        // dry near-surface w-mode grows (seed 52°N, explosion 60°N/150°W Gulf of Alaska);
        // gives ~3 passes at 52°, ~6 at 60°, while ≤35° (subtropical jet) stays at 0.
        AtomUtils::polar_zonal_filter(u, the.z, &i_topography, 30.0, 12, 3.0);
        AtomUtils::polar_zonal_filter(v, the.z, &i_topography, 30.0, 12, 3.0);
        AtomUtils::polar_zonal_filter(w, the.z, &i_topography, 30.0, 12, 3.0);
        if(do_vbudget){ vb_diff(vb_polar); wb_diff(wb_polar); }   // polar zonal (φ) filter

        // Orographic Shapiro filter — same purpose as the polar filter, but for the
        // steep-orography CFL hot-spots (Andes/Atlas/NZ Alps) the latitude-keyed polar
        // filter doesn't reach. Damps the near-surface 2Δ velocity oscillation at cliffs
        // that the bounded pressure projection alone could not contain. passes=3 (was 1)
        // restores near-surface damping after n_layers_above was trimmed 12→3 to keep
        // Tibet aloft; heavier configs (n_layers_above=5, passes=6) tested 2026-05-31
        // SPREAD the Gulf-of-Alaska coastal blow-up across more cells (each pass averages
        // the ±100 cap into neighbours) — wrong tool, the runaway is forcing-driven, not
        // a 2Δ checkerboard. Use this gentle setting and attack the MC forcing instead.
        AtomUtils::orographic_shapiro_filter(u, i_topography, /*steep_threshold=*/2, /*n_layers_above=*/3, /*passes=*/3);
        AtomUtils::orographic_shapiro_filter(v, i_topography, /*steep_threshold=*/2, /*n_layers_above=*/3, /*passes=*/3);
        AtomUtils::orographic_shapiro_filter(w, i_topography, /*steep_threshold=*/2, /*n_layers_above=*/3, /*passes=*/3);
        if(do_vbudget){ vb_diff(vb_orog); wb_diff(wb_orog); }   // orographic Shapiro filter

        // NOTE (2026-06-08): an orographic Shapiro filter on the SCALAR fields was
        // tested here and REVERTED. Energy-budget tracing of the cliff cell (5,28,209,
        // Cook Inlet, i_topography=5) showed its iter-357 cooling is a real zonal-advection
        // 2Δ checkerboard (−w·∂t/∂φ), and filtering t DID hold that cell (t≈0.999 vs
        // crashing to 0.56). BUT the cliff is NOT the first-to-fail cell: the first NaN is
        // a u-velocity blow-up at the 62°N / k=0 upper-troposphere meridian seam (i≈36,
        // ~11 km), reached at iter 357 while the cliff is still only t≈0.75. The t-filter
        // perturbed the global field enough to tip that seam ~12 iters EARLIER (357→343/345
        // for passes 3/1), a net regression. The cliff is a secondary mode; the seam is the
        // real target. See [[project-cook-inlet-moist-runaway]].

        // Radial (i) de-checkerboarding. The 2Δ grid-scale checkerboard that seeds the
        // near-surface CFL blow-up has its purest component on the radial axis, and no other
        // filter (polar=k, orographic=j+k steep-only) reaches it. The vertical velocity u gets
        // a plain 1-2-1 pass — it carries little resolved shear and this annihilates the i=1
        // high-latitude 2Δ spike. For v and w a 4th-order Shapiro is used instead: it still
        // removes the 2Δ mode completely (CFL guard) but preserves the resolved vertical shear.
        // A 1-2-1 on v,w run EVERY iteration measurably erodes the jet's thermal-wind shear and
        // the Hadley/Ferrel cells' two-branch v structure, spinning the circulation down despite
        // a steady baroclinic (equator-pole) temperature gradient; the 4th-order filter does not.
        // ⚠️ A/B KNOB 2026-07-21 (ATM_RADIAL_SHAPIRO_STRENGTH, default 1.0 = bit-identical).
        // The column-integrated w-momentum budget (scratchpad/column_radial_budget.py) showed
        // these radial Shapiro passes on v,w are the DOMINANT net sink of extratropical-jet
        // momentum (~85% of Mdot_net at 30-60°, ~6x the resolved dynamics; the ocean has no
        // radial velocity Shapiro at all). The 4th-order _ho variant was already chosen for v,w
        // to spare the resolved shear, but it still dominates. This scales the filter STRENGTH so
        // we can A/B whether easing it slows the jet spin-down WITHOUT re-triggering the radial 2Δ
        // checkerboard / near-surface CFL blow-up it guards against. 0 = filter off (CFL risk).
        static const double radial_shapiro_strength = [](){
            const char* e = getenv("ATM_RADIAL_SHAPIRO_STRENGTH"); return e ? atof(e) : 1.0; }();
        AtomUtils::radial_shapiro_filter   (u, i_topography, /*passes=*/2, radial_shapiro_strength);
        AtomUtils::radial_shapiro_filter_ho(v, i_topography, /*passes=*/2, radial_shapiro_strength);
        AtomUtils::radial_shapiro_filter_ho(w, i_topography, /*passes=*/2, radial_shapiro_strength);
        if(do_vbudget){ vb_diff(vb_radial); wb_diff(wb_radial);   // radial (vertical) Shapiro filter  [prime spin-down suspect]
            write_v_momentum_budget(iter_n, vb_dyn, vb_polar, vb_orog, vb_radial);
            write_w_momentum_budget(iter_n, wb_dyn, wb_polar, wb_orog, wb_radial);
        }

        // Radial de-checkerboarding for the SCALARS at orographic columns. The earlier
        // velocity radial filters do nothing for t/c/cloud/ice, which carry their own
        // single-cell 2Δz vertical checkerboard at the orographic condensation level — the
        // dry seed of the NZ-Alps blow-up (cold cell ~surface+7 over the steep Alps,
        // [[project_nz_alps_t_checkerboard]]). Extremum-gated + steep-column-confined so it
        // touches only the actual checkerboard cells and leaves the (healthy) bulk scalar
        // field bit-unchanged — avoiding the global perturbation that reverted the 2026-06-08
        // horizontal scalar filter. n_layers_above=10 reaches the surf+7 mode at NZ (surf=6).
        AtomUtils::orographic_radial_shapiro_filter(t,     i_topography, /*steep=*/2, /*n_layers_above=*/10, /*passes=*/2);
        AtomUtils::orographic_radial_shapiro_filter(c,     i_topography, /*steep=*/2, /*n_layers_above=*/10, /*passes=*/2);
        AtomUtils::orographic_radial_shapiro_filter(cloud, i_topography, /*steep=*/2, /*n_layers_above=*/10, /*passes=*/2);
        AtomUtils::orographic_radial_shapiro_filter(ice,   i_topography, /*steep=*/2, /*n_layers_above=*/10, /*passes=*/2);
        groundProbe(*this, "filters (polar, orographic, radial)", iter_n, nm);
        // ==============================================================================================

        // Soft steep-massif field smoothing (2026-06-10, user request). The init-time terrain
        // massif smoothing fixed the SURVIVAL (steep ramparts were the runaway driver), but the
        // residual steepest columns keep a locally unphysical field aloft (user: saturated p_dyn
        // block + bad u/v/w above the Himalaya, while smooth-contour South Pole behaves well).
        // Gently smooth u,v,w,p_dyn ONLY over the HIGH+STEEP contour columns (same narrow mask
        // as the terrain smoothing), reaching deep up the troposphere — so the near-orography
        // field is cleaned WITHOUT touching the broad real flow, plains/coasts, or the i=0
        // ocean vortices. Single gentle pass. See [[project-upper-velocity-secular-growth]].
        AtomUtils::steep_massif_field_smoothing(u,     i_topography, 6, 3, /*deep=*/30, /*passes=*/1);
        AtomUtils::steep_massif_field_smoothing(v,     i_topography, 6, 3, /*deep=*/30, /*passes=*/1);
        AtomUtils::steep_massif_field_smoothing(w,     i_topography, 6, 3, /*deep=*/30, /*passes=*/1);
        AtomUtils::steep_massif_field_smoothing(p_dyn, i_topography, 6, 3, /*deep=*/30, /*passes=*/1);

        // NOTE (2026-06-09): a meridional (j/θ) Shapiro filter was added here and REMOVED.
        // It bought only +8 iters against the iter-483 NaN (a symptom-only palliative — the
        // real cause is the pressure/divergence loop at the Tian Shan, see
        // [[project-upper-velocity-secular-growth]]) AND it smoothed away the emergent i=0
        // vortices that are a healthy-run validation signal ([[project-emergence-validation]]).
        // Net negative; do not re-add. Radial (i) + polar zonal (k) filtering is retained.

        // (Upper-troposphere Rayleigh sponge re-tested 2026-06-09 with i_start=30,
        // alpha_max=0.2 against the iter-483 upper-level velocity blow-up — REVERTED, net
        // negative. It did NOT touch the secular growth (diag62N max|u| peaks at i=25,
        // BELOW i_start=30, and was identical with/without the sponge: 0.230 vs 0.231 at
        // iter 320), and relaxing the zonal anomaly aloft perturbed the sensitive k=0 seam
        // mode → crash moved 483→479 and the seed RELOCATED from the 40°N/62°E Pamir column
        // to the 55°N/0°E meridian seam at i=36 (10.9 km). Confirms the rupture point is
        // whack-a-mole: the energy source is the secular velocity growth in the 55–62°N
        // band centred at i≈25; the seam is just the weakest point where it erupts. The
        // existing bcPhi 2-pass seam Shapiro (BC_Atm.h) already covers the seam and is not
        // enough. Attack the growth source, not the rupture point.)
        // AtomUtils::upper_rayleigh_sponge(u, 30, 0.2);
        // AtomUtils::upper_rayleigh_sponge(v, 30, 0.2);
        // AtomUtils::upper_rayleigh_sponge(w, 30, 0.2);

        // Near-surface coastal velocity HARD CAP — last-resort ceiling for the dry-seeded
        // velocity runaway at steep coasts (Gulf-of-Alaska 60°N/151°W). The slope cap
        // skips ocean↔land cliffs and bcVelSurfSur is init-only; without an in-loop RHS
        // friction term, coastal pressure-gradient force drives a linear velocity growth
        // that saturates at the ±100 m/s BC cap. At the bottom `layers` air cells of a
        // coastal/sloped column, if |u_nondim| > 3.0 (=30 m/s), clamp to ±3.0. Rate=1.0
        // selects the hard-clamp branch (Rayleigh form rounds 6-7 was too weak — per-step
        // RHS forcing >> %-damping). layers=8: the runaway is at i≈5 (298 m) above the
        // OCEAN side of the Cook Inlet coast, not at the land cliff itself — layers=3
        // (round 8) only reached i=0..2 over ocean columns and missed the actual blow-up.
        // 8 covers i_topo..i_topo+7 = 0..7 (≈440 m) above ocean / 298 m..1.5 km over land.
        AtomUtils::coastal_velocity_sponge(u, i_topography, 3.0, 1.0, 12);
        AtomUtils::coastal_velocity_sponge(v, i_topography, 3.0, 1.0, 12);
        AtomUtils::coastal_velocity_sponge(w, i_topography, 3.0, 1.0, 12);
        groundProbe(*this, "steep-massif smoothing, sponge", iter_n, nm);

        UtilsAtm(*this).findResiduumAtm();

        UtilsAtm(*this).storeIntermediateData3D(1.0);
        groundProbe(*this, "residuum, storeIntermediate", iter_n, nm);

        // Interactive radiation, per mode: (A) re-solve MLR on the current field to refresh the
        // t_eq relaxation target every teq_refresh_stride iters; (B) apply MLR as a direct
        // radiative heating on T every iteration. Either way the radiation tracks the evolving
        // climate (water-vapour feedback, CO2) instead of being frozen at the initial state.
        if (radiation_mode == 1 && iter_n % teq_refresh_stride == 0)
            refresh_radiative_teq();                            // A: refresh MLR -> t_eq target
        else if (radiation_mode == 2) {
            apply_radiative_heating();                          // B: MLR direct heating on T
            groundProbe(*this, "apply_radiative_heating (MLR+blend+couple)", iter_n, nm);
            // ATM_PROGNOSTIC_T=1 (fix (1), 2026-11-26): the RK step builds the next t from tn, which
            // storeIntermediateData3D() copied just BEFORE this heating, so every interior level lost the
            // radiative change each iteration (traced: level im-2 back to ~221 K after every RK step) and only
            // the lid, which the RK loop does not integrate, kept it. Carry the heated t into tn so the
            // radiation reaches the interior. With the prescribed profile densities() overwrites t anyway, so
            // this runs only under the knob and a run without it stays bit-identical.
            if (ThermoAtm::prognosticT()) {
                #pragma omp parallel for collapse(2) schedule(static)
                for (int i = 0; i < im; i++)
                    for (int j = 0; j < jm; j++)
                        for (int k = 0; k < km; k++)
                            tn.x[i][j][k] = t.x[i][j][k];
            }
            // MLR has just rebuilt albedo.y from the current condensate, so this is the
            // point at which the model's own albedo is known. Relax t_skin toward the
            // energy-balance value it implies; densities() picks the new value up on the
            // next iteration when it re-imposes the isothermal top.
            updateSkinTemperature(iter_n % diagnosticStride() == 0);
            groundProbe(*this, "updateSkinTemperature", iter_n, nm);
        }
        else if (radiation_mode == 4 && iter_n % teq_refresh_stride == 0)
            refresh_radiation_diag();                           // 4: refresh radiation.x diag (t unchanged)
        else if (radiation_mode == 5) {
            if (iter_n % teq_refresh_stride == 0) {
                apply_co2_perturbation(false);                  // 5: WV feedback — rebuild deep t_eq perturbation on the warmed field
                cloud_radiation_diag();                         // 5: refresh radiation.x with clouds + print cloud LW effect
            }
            apply_teq_relaxation();                             // 5: strong relax t -> Scotese+CO2 perturbation
        }

        ThermoAtm(*this).printDataAtm();
        groundProbe(*this, "end of iteration", iter_n, nm);

        // Convergence monitor: sample the slow integral metrics and report secular drift.
        if(conv_stride > 0 && total_iter_count > 0 && total_iter_count % conv_stride == 0){
            double dT_K = 0.0, dKE_abs = 0.0;
            const double mT  = domain_mean_T();
            const double mKE = domain_mean_KE();
            const double dT  = conv_drift(conv_histT,  mT,  dT_K);
            const double dKE = conv_drift(conv_histKE, mKE, dKE_abs);
            const bool warming = (dT < 0.0) || (dKE < 0.0);
            const bool converged = !warming && dT_K < conv_tol_T_K && dKE < conv_tol_pct;
            cout << "      [conv] iter " << total_iter_count
                 << "  T=" << mT << " K  KE=" << mKE << " m2/s2";
            if(warming) cout << "  (warming up)";
            else cout << "  drift: T=" << dT_K << " K (" << dT << "%)  KE=" << dKE
                      << "%/window" << (converged ? "  -> CONVERGED (both < tol)" : "");
            cout << std::endl;
            std::ofstream cf(output_path + "/convergence.csv", std::ios::app);
            if(cf) cf << total_iter_count << "," << mT << "," << (warming?0.0:dT) << ","
                      << (warming?0.0:dT_K) << "," << mKE << "," << (warming?0.0:dKE) << ","
                      << (converged?1:0) << "\n";
        }

        // Checkpoint the full 3D state once total_iter_count reaches the requested iter.
        if(checkpoint_save_iter >= 0 && total_iter_count == checkpoint_save_iter)
            save_state(checkpoint_save_iter, Ma);

        // Periodic restart checkpoints every 100 iters, but ONLY once the run is clean
        // (no non-finite cell in any serialized prognostic field) so we never write a
        // NaN state that would later poison restart_from_iter. Files land at
        // output_path/atm_restart_<Ma>Ma_<total_iter_count>.bin (Ma+iter stamped, so a
        // paleo chain of several time-slices never clobbers another slice's restart).
        {
            const int restart_save_stride = restart_stride;
            if(restart_save_stride > 0 && total_iter_count > 0
               && total_iter_count % restart_save_stride == 0){
                bool clean = true;
                for(Array* a : restart_arrays()){
                    for(int i = 0; i < im && clean; i++)
                        for(int j = 0; j < jm && clean; j++)
                            for(int k = 0; k < km && clean; k++)
                                if(!AtomUtils::is_finite_safe(a->x[i][j][k])) clean = false;
                }
                if(clean)
                    save_state(total_iter_count, Ma);
                else
                    cout << "      AGCM: restart checkpoint SKIPPED at iter "
                         << total_iter_count << " — non-finite cell present (not clean)" << endl;
            }
        }

    }  // end iter_n


    cout << endl << "      AGCM: run_3D_loop atm ended ..........................." << endl;
}
/*
*
*/
void cAtmosphereModel::Run(){

    std::time_t Run_start;

    struct tm * timeinfo_begin;

    std::time(&Run_start);

    timeinfo_begin = std::localtime(&Run_start);

    std::cout << std::endl << std::endl;
    std::cout << " ... AGCM: time and date at run time begin:   " 
        << std::asctime(timeinfo_begin);
    std::cout << std::endl << std::endl;




    mkdir(output_path.c_str(), 0777);

    if(!has_printed_welcome_msg)  print_welcome_msg();

    for(int i = time_start; i <= time_end; i+=time_step){
        RunTimeSlice(i);
    }

    print_final_remarks();




    std::time_t Run_end;

    struct tm * timeinfo_end;

    std::time(&Run_end);

    timeinfo_end = std::localtime(&Run_end);

    std::cout << " ... AGCM: time and date at run time end:   " 
        << std::asctime(timeinfo_end) << std::endl;

    int Run_total = Run_end - Run_start;
    int Run_total_minutes = Run_total/60;
    int Run_total_hours = Run_total_minutes/60;

    std::cout <<  " ... AGCM: computer time needed for Ma = " << time_start 
        << " to Ma = " << time_end << " in " << time_step << " Ma steps:     "
        << Run_total << " seconds" << std::endl
        << " ... compares to:" << std::endl << std::endl
        << setw(30) << setfill(' ') << Run_total_hours 
        << " hours" << std::endl
        << setw(30) << setfill(' ') << Run_total_minutes 
        << " minutes" << std::endl
        << setw(30) << setfill(' ') << Run_total%60 
        << " seconds" << std::endl << std::endl
        << std::endl;
}
/*
*
*/
