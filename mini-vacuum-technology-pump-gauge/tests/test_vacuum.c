#include "vacuum_types.h"
#include "vacuum_pump.h"
#include "vacuum_gauge.h"
#include "vacuum_system.h"
#include "vacuum_gas_flow.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include <stdlib.h>

static int run = 0, pass = 0, fail = 0;
#define T(name) do { run++; printf("  %s... ", name); } while(0)
#define P() do { printf("PASS\n"); pass++; } while(0)
#define F(m) do { printf("FAIL: %s\n", m); fail++; } while(0)
#define A(cond, msg) do { if(!(cond)){F(msg);return;} } while(0)
#define AEQ(a,b,msg) do { if((a)!=(b)){printf("FAIL: %s (%d!=%d)\n",msg,(int)(a),(int)(b));fail++;return;} } while(0)
#define AFEQ(a,b,t,msg) do { if(fabs((a)-(b))>(t)){printf("FAIL: %s\n",msg);fail++;return;} } while(0)
#define AFGE(a,b,msg) do { if((a)<(b)){printf("FAIL: %s\n",msg);fail++;return;} } while(0)
#define AFGT(a,b,msg) do { if((a)<=(b)){printf("FAIL: %s\n",msg);fail++;return;} } while(0)
#define TL 1e-6
#define TL2 1e-3

static void t_regime(void){T("Regime");AEQ(vacuum_classify_regime(1.013e5),VACUUM_LOW,"Atm=Low");AEQ(vacuum_classify_regime(1e-5),VACUUM_HIGH,"1e-5=HV");AEQ(vacuum_classify_regime(1e-10),VACUUM_ULTRA_HIGH,"UHV");P();}
static void t_units(void){T("Units");AFEQ(vacuum_pa_to_torr(101325.0),760.0,TL2,"Torr");AFEQ(vacuum_pa_to_mbar(100000.0),1000.0,TL,"mbar");P();}
static void t_gasprops(void){T("GasProperties");GasProperties p;gas_properties_get(GAS_N2,&p);AFEQ(p.molar_mass_kg,28.0134e-3,TL,"N2");gas_properties_get(GAS_AR,&p);AFEQ(p.molar_mass_kg,39.948e-3,TL,"Ar");P();}
static void t_pumptype(void){T("PumpType");A(strlen(pump_type_name(PUMP_TURBOMOLECULAR))>0,"TMP name");A(pump_is_dry(PUMP_TURBOMOLECULAR),"TMP dry");A(!pump_is_dry(PUMP_ROTARY_VANE),"RV oil");P();}
static void t_throughput(void){T("Throughput");AFEQ(pump_throughput(1.0,0.5),0.5,TL,"Q");P();}
static void t_effspeed(void){T("EffSpeed");AFEQ(pump_effective_speed(0.1,0.1),0.05,TL,"S+C");P();}
static void t_compratio(void){T("CompRatio");AFEQ(pump_compression_ratio(1.0,1e6),1e6,TL,"K");P();}
static void t_parlaws(void){T("Combination");AFEQ(pump_speed_parallel(0.05,0.03),0.08,TL,"par");AFEQ(pump_speed_series(0.1,0.1),0.05,TL,"ser");P();}
static void t_pumpspecs(void){T("PumpSpec");PumpSpec s;pump_spec_init_rotary_vane(&s,0.005);AEQ(s.type,PUMP_ROTARY_VANE,"RV");pump_spec_init_turbomolecular(&s,0.3);AEQ(s.type,PUMP_TURBOMOLECULAR,"TMP");AFGT(s.rotational_speed_rpm,10000.0,"TMP fast");pump_spec_init_cryogenic(&s,0.5);AEQ(s.type,PUMP_CRYOGENIC,"Cryo");pump_spec_init_ion(&s,0.05);AEQ(s.type,PUMP_ION,"Ion");P();}
static void t_gaugespecs(void){T("GaugeSpec");GaugeSpec g;gauge_spec_init_pirani(&g);AEQ(g.type,GAUGE_PIRANI,"Pirani");A(g.gas_dependent,"gas-dep");gauge_spec_init_bayard_alpert(&g);AEQ(g.type,GAUGE_HOT_CATHODE_BA,"BA");AFGT(g.sensitivity_A_Pa,0.0,"sens");gauge_spec_init_capacitance_manometer(&g,1333.0);A(!g.gas_dependent,"CDG gas-indep");P();}
static void t_ion_eq(void){T("IonGauge");AFEQ(gauge_ion_current(1e-7,0.075,1e-3),7.5e-12,1e-14,"I");AFEQ(gauge_pressure_from_ion_current(7.5e-12,0.075,1e-3),1e-7,1e-10,"P");AFEQ(gauge_xray_limit(0.075,5e-12,1e-3),6.67e-8,1e-10,"X-ray");P();}
static void t_gascorr(void){T("GasCorr");AFEQ(gauge_correct_for_gas(1.29e-5,1.29),1e-5,TL,"Ar");P();}
static void t_recommend(void){T("Recommend");AEQ(gauge_recommend_for_pressure(1e-10),GAUGE_EXTRACTOR,"XHV");AEQ(gauge_recommend_for_pressure(1e-8),GAUGE_HOT_CATHODE_BA,"UHV");P();}
static void t_calib(void){T("Calibrate");double sl,off;gauge_calibrate_two_point(1e-6,0.8e-6,1e-4,0.9e-4,&sl,&off);AFGT(gauge_apply_calibration(0.5e-5,sl,off),0.0,"cal");P();}
static void t_regr(void){T("Regression");double ref[]={1e-7,1e-6,1e-5,1e-4};double r[]={0.9e-7,0.95e-6,1.02e-5,1.01e-4};double in,sl;double r2=gauge_calibrate_linear_regression(4,ref,r,&in,&sl);AFGE(r2,0.99,"R2");P();}
static void t_leak(void){T("LeakRate");AFEQ(gauge_leak_rate_from_rise(0.1,1e-4),1e-5,TL,"Q");P();}
static void t_ndens(void){T("NumDensity");double n=vacuum_number_density(101325.0,273.15);AFEQ(n,2.69e25,5e22,"Loschmidt");P();}
static void t_mfp(void){T("MeanFreePath");AFEQ(vacuum_mean_free_path(101325.0,273.15,3.64e-10),6.8e-8,1e-8,"STP");AFGT(vacuum_mean_free_path(1e-6,296.0,3.64e-10),1000.0,"HV");P();}
static void t_kn(void){T("Knudsen");double Kn=vacuum_knudsen_number(6.8e-8,0.01);AEQ(vacuum_flow_regime(Kn),0,"Viscous");Kn=vacuum_knudsen_number(6800.0,0.01);AEQ(vacuum_flow_regime(Kn),2,"Molecular");P();}
static void t_molspeed(void){T("MolSpeed");GasProperties he;gas_properties_get(GAS_HE,&he);double v=vacuum_mean_molecular_speed(296.0,he.molecular_mass_kg);AFGT(v,1000.0,"He>1km/s");P();}


static void t_cond_tube(void){T("CondTube");GasProperties n2;gas_properties_get(GAS_N2,&n2);double C=vacuum_conductance_tube_molecular(0.1,1.0,296.0,n2.molecular_mass_kg);AFGT(C,0.05,"C>50L/s");double C2=vacuum_conductance_tube_molecular(0.2,1.0,296.0,n2.molecular_mass_kg);AFEQ(C2/C,8.0,0.5,"d3");P();}
static void t_cond_orif(void){T("CondOrifice");GasProperties n2;gas_properties_get(GAS_N2,&n2);AFGT(vacuum_conductance_orifice_molecular(1e-4,296.0,n2.molecular_mass_kg),0.005,"C>0");P();}
static void t_cond_net(void){T("CondNetwork");double C[]={1.0,2.0,3.0};AFEQ(vacuum_conductance_parallel(C,3),6.0,TL,"par");AFEQ(vacuum_conductance_series(C,3),0.5454545,1e-5,"ser");P();}
static void t_claus(void){T("Clausing");double a=vacuum_clausing_factor(0.01,0.1);AFGT(a,0.03,"alpha");AFGT(0.3,a,"<0.3");P();}
static void t_pd_simple(void){T("PumpDown");AFEQ(pump_down_time_simple(0.1,0.05,1e5,1.0),23.0258,0.1,"t");AFEQ(pump_down_time_simple(0.1,0.05,1.0,1.0),0.0,TL,"zero");P();}
static void t_pd_outgas(void){T("PumpDown+Outgas");AFGT(pump_down_time_with_outgassing(0.1,0.05,1.0,0.1,1e-4),0.0,"finite");P();}
static void t_pd_2stage(void){T("TwoStage");double t1,t2;AFGT(pump_down_time_two_stage(0.1,0.01,0.05,1e5,10.0,1e-5,1e-6,&t1,&t2),0.0,"total>0");P();}
static void t_sel(void){T("PumpSelect");PumpSpec pr,rr;AEQ(pump_select_system(1e-10,0.2,true,1.0,&pr,&rr),0,"ok");A(pump_is_dry(pr.type),"dry");P();}
static void t_backing(void){T("BackingSpeed");AFEQ(pump_calc_backing_speed(0.3,1.0,30.0),0.01,TL,"S");P();}
static void t_speedcurve(void){T("SpeedCurve");PumpingSpeedCurve c;SpeedCurvePoint p[]={{1e-2,0.07},{1e-1,0.10},{1e0,0.10},{1e1,0.10},{1e2,0.09},{1e3,0.05}};pump_speed_curve_create(&c,PUMP_ROTARY_VANE,p,6);AEQ(c.n_points,6,"n");AFGT(pump_speed_curve_interpolate(&c,0.5),0.08,"interp");pump_speed_curve_destroy(&c);P();}
static void t_sccm(void){T("SCCM");double Q=gas_flow_sccm_to_throughput(100.0);AFEQ(Q,0.168875,0.001,"Q");AFEQ(gas_flow_throughput_to_sccm(Q),100.0,0.1,"roundtrip");P();}
static void t_sys_size(void){T("SysSize");double Sr,Shv;PumpType rt,ht;AEQ(vacuum_system_size(0.5,3.0,1e-6,600.0,true,&Sr,&Shv,&rt,&ht),0,"ok");AFGT(Shv,0.0,"Shv");P();}
static void t_pvd(void){T("PVD");VacuumSystemConfig cfg;AEQ(vacuum_design_pvd_system(0.2,50.0,&cfg),0,"ok");AFGT(cfg.high_vacuum_pump.pumping_speed_m3s,0.0,"sized");A(cfg.n_gauges>=1,"gauges");free(cfg.gauges);P();}
static void t_space(void){T("SpaceSim");VacuumSystemConfig cfg;AEQ(vacuum_design_space_simulator(50.0,&cfg),0,"ok");AEQ(cfg.high_vacuum_pump.type,PUMP_CRYOGENIC,"cryo");free(cfg.gauges);P();}
static void t_beamline(void){T("Beamline");VacuumSystemConfig cfg;AEQ(vacuum_design_accelerator_beamline(20.0,0.05,&cfg),0,"ok");AEQ(cfg.high_vacuum_pump.type,PUMP_ION,"ion");free(cfg.gauges);P();}
static void t_cost(void){T("Cost");VacuumSystemConfig cfg;vacuum_design_pvd_system(0.2,50.0,&cfg);double cap,ann,tco;vacuum_estimate_cost(&cfg,&cap,&ann,&tco);AFGT(cap,10000.0,"cap");AFGT(ann,1000.0,"ann");AFGT(tco,cap,"TCO>cap");free(cfg.gauges);P();}
static void t_metrics(void){T("Metrics");AFEQ(vacuum_system_efficiency(0.08,0.10),0.8,TL,"eta");AFGT(vacuum_annual_energy(500.0,200.0,0.8),4000.0,"kWh");P();}
static void t_mc(void){T("MonteCarlo");double a=gas_flow_monte_carlo_transmission(0.02,0.05,0.0,20000);AFGT(a,0.25,"short>0.25");AFGE(1.0,a,"<=1");double a2=gas_flow_monte_carlo_transmission(0.01,0.5,0.0,20000);AFGT(a,a2,"longer<shorter");P();}
static void t_mixture(void){T("MixtureCond");double x[]={0.8,0.2};GasSpecies s[]={GAS_N2,GAS_AR};AFGT(gas_flow_mixture_conductance(x,s,2,0.1,0.5,296.0),0.0,"C>0");P();}
static void t_sepfact(void){T("Separation");AFGT(gas_flow_separation_factor(GAS_HE,GAS_N2),2.0,"He/N2");P();}

int main(void){
    printf("=== Vacuum Technology Test Suite ===\n\n");
    printf("--- L1 ---\n");t_regime();t_units();t_gasprops();t_pumptype();
    printf("\n--- L2 ---\n");t_throughput();t_effspeed();t_compratio();t_parlaws();t_pumpspecs();t_gaugespecs();t_ion_eq();t_gascorr();
    printf("\n--- L3 ---\n");t_recommend();t_calib();t_regr();t_leak();
    printf("\n--- L4 ---\n");t_ndens();t_mfp();t_kn();t_molspeed();
    printf("\n--- L5 ---\n");t_cond_tube();t_cond_orif();t_cond_net();t_claus();t_pd_simple();t_pd_outgas();t_pd_2stage();t_sel();t_backing();t_speedcurve();t_sccm();
    printf("\n--- L6 ---\n");t_sys_size();
    printf("\n--- L7 ---\n");t_pvd();t_space();t_beamline();t_cost();t_metrics();
    printf("\n--- L8 ---\n");t_mc();t_mixture();t_sepfact();
    printf("\n========================================\n");
    printf("Tests run: %d, passed: %d, failed: %d\n",run,pass,fail);
    printf("========================================\n");
    return (fail>0)?1:0;
}
