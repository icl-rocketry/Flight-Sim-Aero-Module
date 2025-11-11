#include <iostream>
#include <vector>
#include <cmath>
#include "interpolator.h"
#include "aero_file_converter.h"

class Rocket {
    public:
        std::vector<double> get_geometric_params() {
            std::vector<double> x;
            return x;
        }
};

std::vector<double> get_aero_params(double Mach_n, double AoA, double logRe, Rocket rocket) {
    std::vector<double> rocket_params = rocket.get_geometric_params();
    double Cvf = rocket_params[0]; // forebody volume coefficient
    double Cpl = rocket_params[1]; // crossflow plane lift coefficient
    double Ccl = rocket_params[2]; // crossflow plane centre of lift coefficent 
    double lfd = rocket_params[3]; // forebody fineness ratio
    double lcd = rocket_params[4]; // main body fineness ratio
    double lad = rocket_params[5]; // afterbody fineness ratio
    double dbd = rocket_params[6]; // base to body diameter ratio
    double L = rocket_params[7]; // total length
    double D = rocket_params[8]; // main body diameter
    double fin_sweep = rocket_params[9]; // sweep of rocket fins
    double rcd = rocket_params[10]; // fin root chord
    double tcd = rocket_params[11]; // fin tip chord
    double spand = rocket_params[12]; // fin semi-span
    double gapd = rocket_params[13]; // fin root gap
    double led = rocket_params[14]; // ratio of distance between leading edge of fin root to the nose tip and the body diameter
    double ld = rocket_params[15]; // total fineness ratio of the rocket
    double xm = rocket_params[16]; // distance from nose tip to centre of gravity 
    double xml = rocket_params[17]; // xm normalised by rocket length
    double xcl = rocket_params[18]; // distance of the volume centroid to the nose tip
    double k_n = rocket_params[19]; // centroid factor for nose shape
    double k_b = rocket_params[20]; // centroid factor for boat tail
    double t_fin = rocket_params[21];
    double num_fins = rocket_params[22];

    double Re = pow(10, logRe);
    double beta = sqrt(abs(pow(Mach_n, 2) - 1));
    if (Mach_n > 0.8 || Mach_n <= pow(1.36, 0.5)) {
        beta = 0.64;
    } 
    if (beta > 1.0 && beta < 1.001) {
        beta = 1.001;
    }

    DataTable2D normal_force_slope_invicid_data, skin_friction_coeff_data, boundary_layer_disp_thickness_data, normal_force_slope_vortex_data, base_drag_SubS_data, F1_data, angle_drag_data;
    DataTable3D overflow_factor_data, pitch_normal_slope_ratio_data, finSubsonic_data, finSupersonic_data, finCentreSubsonic_data, finCentreSupersonic_data, base_drag_TS_data, base_drag_SupS_data, boat_tail_drag_SubS_data, boat_tail_drag_TS_data, boat_tail_drag_SupS_data; 

    const std::string invicid = "invicid.csv";
    const std::string overflowFactor = "overflowFactor.csv";
    const std::string skin_friction = "skin_friction.csv";
    const std::string displacemenThickness = "displacemenThickness.csv";
    const std::string momentRatio = "momentRatio.csv";
    const std::string vortexGeneration = "vortexGeneration.csv";
    const std::string finSubsonic = "finSubsonic.csv";
    const std::string finSupersonic = "finSupersonic.csv";
    const std::string finCentreSubsonic = "finCentreSubsonic.csv";
    const std::string finCentreSupersonic = "finCentreSupersonic.csv";
    const std::string base_drag_SubS = "baseDragSubsonic.csv";
    const std::string base_drag_TS = "baseDragTransonic.csv";
    const std::string base_drag_SupS = "baseDragSupersonic.csv";
    const std::string BT_drag_SubS = "boattailDragSubsonic.csv";
    const std::string BT_drag_TS = "boattailDragTransonic.csv";
    const std::string BT_drag_SupS = "boattailDragSupersonic.csv";
    const std::string F1 = "f1.csv";
    const std::string angleD = "angleDrag.csv";
    
    // later move this to a separate function to ensure that it is not done at each timestep
    bool success_1 = parse_2d(
        invicid,
        normal_force_slope_invicid_data.row_headers,
        normal_force_slope_invicid_data.col_headers,
        normal_force_slope_invicid_data.data
    );
    const std::string overflow_factor_separator = "M";
    bool success_2 = parse_3d(
        overflowFactor,
        overflow_factor_data.row_headers,
        overflow_factor_data.col_headers,
        overflow_factor_data.sep_headers,
        overflow_factor_data.data,
        overflow_factor_separator
    );
    bool success_3 = parse_2d(
        skin_friction,
        skin_friction_coeff_data.row_headers,
        skin_friction_coeff_data.col_headers,
        skin_friction_coeff_data.data
    );
    bool success_4 = parse_2d(
        displacemenThickness,
        boundary_layer_disp_thickness_data.row_headers,
        boundary_layer_disp_thickness_data.col_headers,
        boundary_layer_disp_thickness_data.data
    );
    const std::string moment_ratio_separator = "M";
    bool success_5 = parse_3d(
        momentRatio,
        pitch_normal_slope_ratio_data.row_headers,
        pitch_normal_slope_ratio_data.col_headers,
        pitch_normal_slope_ratio_data.sep_headers,
        pitch_normal_slope_ratio_data.data,
        moment_ratio_separator
    );
    bool success_6 = parse_2d(
        vortexGeneration,
        normal_force_slope_vortex_data.row_headers,
        normal_force_slope_vortex_data.col_headers,
        normal_force_slope_vortex_data.data
    );
    const std::string fin_normal_separator = "lambda";
    bool success_7 = parse_3d(
        finSubsonic,
        finSubsonic_data.row_headers,
        finSubsonic_data.col_headers,
        finSubsonic_data.sep_headers,
        finSubsonic_data.data,
        fin_normal_separator
    );
    bool success_8 = parse_3d(
        finSupersonic,
        finSupersonic_data.row_headers,
        finSupersonic_data.col_headers,
        finSupersonic_data.sep_headers,
        finSupersonic_data.data,
        fin_normal_separator
    );
    bool success_9 = parse_3d(
        finCentreSubsonic,
        finCentreSubsonic_data.row_headers,
        finCentreSubsonic_data.col_headers,
        finCentreSubsonic_data.sep_headers,
        finCentreSubsonic_data.data,
        fin_normal_separator
    );
    bool success_10 = parse_3d(
        finCentreSupersonic,
        finCentreSupersonic_data.row_headers,
        finCentreSupersonic_data.col_headers,
        finCentreSupersonic_data.sep_headers,
        finCentreSupersonic_data.data,
        fin_normal_separator
    ); 
    bool success_11 = parse_2d(
        base_drag_SubS,
        base_drag_SubS_data.row_headers,
        base_drag_SubS_data.col_headers,
        base_drag_SubS_data.data
    ); 
    const std::string BD_separator = "M";
    bool success_12 = parse_3d(
        base_drag_TS,
        base_drag_TS_data.row_headers,
        base_drag_TS_data.col_headers,
        base_drag_TS_data.sep_headers,
        base_drag_TS_data.data,
        BD_separator
    ); 
    bool success_13 = parse_3d(
        base_drag_SupS,
        base_drag_SupS_data.row_headers,
        base_drag_SupS_data.col_headers,
        base_drag_SupS_data.sep_headers,
        base_drag_SupS_data.data,
        BD_separator
    );
    bool success_14 = parse_3d(
        BT_drag_SubS,
        boat_tail_drag_SubS_data.row_headers,
        boat_tail_drag_SubS_data.col_headers,
        boat_tail_drag_SubS_data.sep_headers,
        boat_tail_drag_SubS_data.data,
        BD_separator
    );
    bool success_15 = parse_3d(
        BT_drag_TS,
        boat_tail_drag_TS_data.row_headers,
        boat_tail_drag_TS_data.col_headers,
        boat_tail_drag_TS_data.sep_headers,
        boat_tail_drag_TS_data.data,
        BD_separator
    );
    bool success_16 = parse_3d(
        BT_drag_SupS,
        boat_tail_drag_SupS_data.row_headers,
        boat_tail_drag_SupS_data.col_headers,
        boat_tail_drag_SupS_data.sep_headers,
        boat_tail_drag_SupS_data.data,
        BD_separator
    );
    bool success_17 = parse_2d(
        F1,
        F1_data.row_headers,
        F1_data.col_headers,
        F1_data.data
    ); 
    bool success_18 = parse_2d(
        angleD,
        angle_drag_data.row_headers,
        angle_drag_data.col_headers,
        angle_drag_data.data
    );

    if (!success_1 || !success_2 || !success_3 || !success_4 || !success_5 || !success_6 || !success_7 || !success_8 || !success_9 || !success_10 || !success_11 || !success_12 || !success_13 || !success_14 || !success_15 || !success_16 || !success_17 || !success_18) {
        std::cout << "CSV data not loaded correctly." << std::endl;
    } else {
        std::cout << "CSV data loaded correctly." << std::endl;
    }

    double Cna_invicid = interp2(
        normal_force_slope_invicid_data.data,
        normal_force_slope_invicid_data.row_headers,
        normal_force_slope_invicid_data.col_headers,
        Mach_n,
        lfd
    ); // invicid.csv 2d
    double K = interp3(
        overflow_factor_data.data,
        overflow_factor_data.row_headers,
        overflow_factor_data.col_headers,
        overflow_factor_data.sep_headers,
        lfd,
        lcd,
        Mach_n
    ); // overflowFactor.csv 3d
    double Cf = 0.001 * interp2(
        skin_friction_coeff_data.data,
        skin_friction_coeff_data.row_headers,
        skin_friction_coeff_data.col_headers,
        Mach_n,
        logRe
    ); // skin_friction.csv 2d
    double dstarL = 0.001 * interp2(
        boundary_layer_disp_thickness_data.data,
        boundary_layer_disp_thickness_data.row_headers,
        boundary_layer_disp_thickness_data.col_headers,
        Mach_n,
        logRe
    ); // displacemenThickness.csv 2d
    double CmCn = interp3(
        pitch_normal_slope_ratio_data.data,
        pitch_normal_slope_ratio_data.row_headers,
        pitch_normal_slope_ratio_data.col_headers,
        pitch_normal_slope_ratio_data.sep_headers,
        lfd,
        lcd,
        Mach_n
    ); // momentRatio.csv 3d
    double Cnc = interp2(
        normal_force_slope_vortex_data.data,
        normal_force_slope_vortex_data.row_headers,
        normal_force_slope_vortex_data.col_headers,
        Mach_n,
        AoA // should be in degrees but check this
    ); // vortexGeneration.csv 2d

    // Equations used in this section from ESDU 89008
    double G = 1.0; // correction factor for non tangent ogive forebodies, assumed 1 for now as it will dpend on rocket composition
    // Calculating normal force slope
    double delta_Cna_dstar = 8 * dstarL * ld;
    double delta_Cnaf = 4.0 * Cf * ld;
    double Cna = G * K * Cna_invicid + delta_Cna_dstar + delta_Cnaf;
    // Calculating pitching moment slope
    double delta_CmaCna = lfd * (Cvf - 0.54); 
    double delta_Cm0a_dstar = -4.0 * dstarL * pow(ld,2);
    double delta_Cm0af = -2.0 * Cf * pow(ld,2);
    double Cm0a = G * K * Cna_invicid * (CmCn + delta_CmaCna) + delta_Cm0a_dstar + delta_Cm0af;

    // Equations used in this section from ESDU 89014
    double AoA_rad = AoA * 3.1415 / 180.0;
    double Cn = Cna * sin(AoA_rad) * cos(AoA_rad) - (2 / 3.1415) * ld * Cpl * Cnc; // Normal force coefficient
    double Cm0 = Cm0a * sin(AoA_rad) * cos(AoA_rad) - (2 / 3.1415) * pow(ld,2) * Cpl * Ccl * Cnc;
    double Cma = Cna * (xml * ld) + Cm0a;
    double Cm = Cm0 + xml * lfd * Cn; // Pitching moment coefficent

    // Correction factors due to the boat tail from ESDU 87033
    double delta_Cna;
    double A = -1.3 * pow(lad,2) + 6.35 * lad - 7.85;
    if (Mach_n >= 0.0 && Mach_n < 1.0) {
        delta_Cna = -2.0 * (1 - pow(dbd,2));
    } else {
        delta_Cna = (-0.6 - 1.4 * exp(A * pow(Mach_n - 1, 0.8))) * (1 - pow(dbd,2));
    }
    double delta_Cdc = (-2.0 - tanh(1.5 * Mach_n * sin(AoA_rad) - 2.4)) * (1 - dbd) * lad;
    double delta_Cn = delta_Cna * sin(AoA_rad) * cos(AoA_rad) * (1 - pow(sin(AoA_rad), 0.6)) + delta_Cdc * pow(sin(AoA_rad),2);
    Cn += delta_Cn;
    double delta_Cm = -delta_Cn * (((L - xm) / D) - 0.5 * lad);
    Cm += delta_Cm;
    double xcp; // distance of centre of pressure to nosecone tip
    if (AoA == 0) {
        Cm = 0;
        xcp = -Cm0a / Cna;
    } else {
        xcp = xml * ld - Cm / Cn;
    }

    // Fin params
    double lam = tcd / rcd;
    double sf = 0.5 * (tcd + rcd) * (spand - gapd);  // * D^2
    double AR = pow((spand - gapd), 2) / sf;
    double back = AR * tan((3.1415 / 180) * fin_sweep);  // back: The distance the midchord of the fin is swept back
    double betaAR = pow(beta, 0.5) * AR; // compresibility corrected aspect ratio

    // Get fin data. Sort out with other interpolation
    double Cna_fin;
    double xOverC;
    if (Mach_n <= 1) {
        Cna_fin = AR * interp3(
            finSubsonic_data.data, 
            finSubsonic_data.row_headers, 
            finSubsonic_data.col_headers, 
            finSubsonic_data.sep_headers, 
            back,
            betaAR, 
            lam
        );
        xOverC = interp3(
            finCentreSubsonic_data.data,
            finCentreSubsonic_data.row_headers,
            finCentreSubsonic_data.col_headers,
            finCentreSubsonic_data.sep_headers,
            back,
            betaAR,
            lam
        );
    }
    else {
        Cna_fin = AR * interp3(
            finSubsonic_data.data, 
            finSubsonic_data.row_headers, 
            finSubsonic_data.col_headers, 
            finSubsonic_data.sep_headers, 
            back,
            betaAR, 
            lam
        ); 
        xOverC = interp3(
            finCentreSupersonic_data.data,
            finCentreSupersonic_data.row_headers,
            finCentreSupersonic_data.col_headers,
            finCentreSupersonic_data.sep_headers,
            back,
            betaAR - back,
            lam
        );
    }
    double xOverD = xOverC * rcd / (2 * (1 + lam + pow(lam,2))) * (3 * (1 + lam));
    double xfl = (led + xOverD) / ld;
    // fin interference
    double r = 0.5 * D;
    double s = spand * D / 2;
    double kbw;
    double kbw_bar;
    double kwb = ((2 / 3.1415) * ((1 + pow(r,4) / pow(s,4)) * (0.5 * atan(0.5 * (s / r - r / s)) + 3.1415 / 4) - (pow(r,2) / pow(s,2)) * ((s / r - r / s) + 2 * atan(r / s)))) / pow((1 - r / s),2);
    double supersonic_threshold = AR * (1 + lam) * (tan(fin_sweep * (3.1415/180)) + beta);

    if (supersonic_threshold < 4) {
        kbw = pow((1 + (r/s)),2);
    } else {
        double B_param = beta * (1/tan(fin_sweep * (3.1415/180)));
        double D_param = 2 * r * beta / (rcd * D);
        double P_param = (ld - rcd - led) * D / (2 * rcd * beta);
        if (P_param > 1) {
            P_param = 1;
        }
        double R_param = P_param + 1 / D_param;
        if (B_param < 1) {
            if (R_param < 1) {
                kbw_bar = ((16 * pow(B_param,0.5) * D_param) / (3.1415 * (B_param + 1))) * ((pow((pow(B_param,1.5) / (pow(D_param,2) * (1 + B_param))) * (((B_param + (1 + B_param) * P_param * D_param) / B_param)), 0.5) - 2) - (B_param / (1 + B_param)) * pow(D_param,-0.5) * pow((B_param * R_param + P_param), 1.5) + B_param * (1 + B_param) * pow(R_param,2) * pow(atan(1 / (D_param * (B_param * R_param + P_param))), 0.5));
            } else {
                kbw_bar = ((16 * pow(B_param, 0.5) * D_param) / (3.1415 * (B_param + 1))) * (((pow(B_param,1.5) / (pow(D_param,2) * (1 + B_param))) * (pow((B_param + (1 + B_param) * P_param * D_param) / B_param,0.5)) - 2) - (B_param / (1 + B_param)) * pow(D_param,-0.5) * pow(B_param * R_param + P_param,1.5) + B_param * (1 + B_param) * pow(R_param,2) * pow(atan(1 / (D_param * (B_param * R_param + P_param))),0.5)) + ((16 * pow(B_param,0.5) * D_param) / (3.1415 * (B_param + 1))) * (((B_param * R_param + 1) * pow((R_param - 1) * (B_param * R_param + 1),0.5)) - (B_param + 1) / pow(B_param,0.5) * pow(atanh((B_param * R_param - B_param) / (B_param * R_param + 1)),0.5) - B_param * (1 + B_param) * pow(R_param,2) * (atan((R_param - 1) / (B_param * R_param + 1)),0.5));
            }
        } else { // supersonic LE (B > 1)
            if (R_param < 1) {
                kbw_bar = ((8 * D_param) / (3.1415 * pow((pow(B_param,2) - 1), 0.5)) * ((-B_param / (1 + B_param)) * pow((B_param * R_param + P_param),2) * acos((R_param + B_param * P_param) / (B_param * R_param + P_param)) + ((B_param * pow((pow(B_param,2) - 1), 0.5)) / (pow(D_param,2) * (1 + B_param))) * (pow((1 + 2 * P_param * D_param),0.5) - 1) - (pow(B_param, 2)) / (pow(D_param,2) * (1 + B_param)) * acos(1 / B_param) + (B_param * pow(R_param,2) * pow((pow(B_param,2) - 1),0.5) * acos(P_param / R_param))));
            } else {
                kbw_bar = ((8 * D_param) / (3.1415 * pow((pow(B_param,2) - 1),0.5)) * ((-B_param / (1 + B_param)) * pow((B_param * R_param + P_param),2) * acos((R_param + B_param * P_param) / (B_param * R_param + P_param)) + ((B_param * pow((pow(B_param,2) - 1),0.5)) / (pow(D_param,2) * (1 + B_param))) * pow((1 + 2 * P_param * D_param),0.5) - 1) - (pow(B_param,2)) / (pow(D_param,2) * (1 + B_param)) * acos(1 / B_param) + (B_param * pow(R_param,2) * pow((pow(B_param,2) - 1), 0.5) * acos(P_param / R_param))) + ((8 * D_param) / (3.1415 * pow((pow(B_param,2) - 1),0.5))) * (pow((B_param * R_param + 1),2) * acos((R_param + B_param) / (B_param * R_param + 1)) - pow((pow(B_param,2) - 1),0.5) * acosh(R_param) + B_param * pow(R_param,2) * pow((pow(B_param,2) - 1),0.5) * (asin(1 / R_param) - 3.1415 / 2));
            }
        }
        kbw = kbw_bar / (beta * Cna_fin * (1 + lam) * ((s / r) - 1));
    }

    double Cva = 1 / 3 * (1 + dbd + pow(dbd,2));
    double V_n = Cvf * lfd;
    double V_c = lcd;
    double V_b = Cva * lad;
    double x_n = k_n * lfd;
    double x_c = lfd + (lcd / 2);
    double x_b = lfd + lcd + (k_b * lad);    
    double xcl = ((V_n * x_n) + (V_c * x_c) + (V_b * x_b)) / (V_n + V_c + V_b);
    double Sf = (tcd + rcd) * (spand - gapd) * pow(D,2) / 4;
    double Sref = 3.1415 * pow(D,2) / 4;
    double F1_val = interp2(
        F1_data.data,
        F1_data.row_headers,
        F1_data.col_headers,
        Mach_n,
        xml
    );
    double F2 = (1.045 * pow(ld,2) - 0.438 * ld + 8.726) / (pow(ld,2) - 1.009 * ld + 12.71);
    double Mw_ = Cma * (Cvf * (xcl - xml) * ld) / ((1 - xml) * pow((dbd),2) - Cvf);
    double Mq_MW_ = -Cna * pow((1 - xml),2) * pow(F1_val * F2 - xml,2) * pow(ld,2);
    double Mfin = Cna_fin * (kwb + kbw) * (Sf / Sref) * pow((xfl - xml),2) * pow(ld,2);
    double Mq = Mq_MW_ - Mw_ - Mfin;

    double Cv = lcd / (ld + lad) + Cva * (lad / (ld + lad)) + Cvf * (lfd / (ld + lad));
    double Csa = 0.5 * (1 + dbd) * pow((1 + 0.25 * pow(((1 - dbd) / lad),2)), 0.5);
    double Csf = (0.2642 * pow(lfd,-2) + 0.6343 * pow(lfd,-1) + 2.214) / (pow(lfd,-1) + 3.402);
    double Cs = lcd / (ld + lad) + Csa * (lad / (ld + lad)) + Csf * (lfd / (ld + lad));

    double Fm1;
    if (Mach_n == 0) {
        Fm1 = 0.1011;
    } else {
        Fm1 = 0.18 * pow(Mach_n,2) / pow((atan(0.4219 * Mach_n)),2);
    }
    double Fm2 = pow((1 + 0.178 * pow(Mach_n,2)),-0.702) / Fm1;
    double B = 2.62105 - 0.0042167 * log10(Fm2 * Re);
    double Cf0 = 0.455 / (Fm1 * pow((log10(Fm2 * Re)),B));
    double lfOverL = lfd / ld;

    double xtrOverL = 0.95 * lfOverL;  
    double F1 = 41.1463 * pow(Re,-0.377849);
    double g = 0.71916 - 0.0164 * log10(Re);
    double h = 0.66584 + 0.02307 * log10(Re);
    double F2 = 1.1669 * pow(log10(Re),3.0336) - 0.001487;
    double Cf = Cf0 * (pow((1 - xtrOverL + F1_val * pow(xtrOverL,g)),h) - F2);
    double Ktr = 1 + 0.36 * xtrOverL - 3.3 * pow(xtrOverL,3);
    double b = lfOverL * (1 - Cvf);
    double Fm = 1.5 * pow(Mach_n,2) * (1 + 1.5 * pow(Mach_n,4));
    double Fb;
    if (b < 0.03) {
        Fb = 0;
    } else if (b < 0.15) {
        Fb = 0.0924 / b + 0.725 * b + 12.2 * pow(b,2);
    } else {
        Fb = 1;
    }
    double Km = 1 + Fm * Fb * pow((1 / ld),2);
    double t_fin_ratio = t_fin / (rcd * D);
    double S_wet_fins = num_fins * 2 * sf * pow(D,2);
    double Cdp_fins = Cf * (1 + 2 * t_fin_ratio) * (S_wet_fins / Sref);
    double CdV_nose = Cf * Ktr * Km * 3.764 * (pow((1 / ld),(-1 / 3)) + 1.75 * pow((1 / ld),(7 / 6)) + 3.48 * pow((1 / ld),(8 / 3)));
    double CdV = CdV_nose;
    double Cdp_body = CdV * (pow(Cv,(2 / 3)) / (2 * pow((2 * 3.1415 * ld),(1 / 3)) * Cs));
    double Cdp = Cdp_body + Cdp_fins;

    double boattailAngle = atan2(1 - dbd, 2) * 180 / 3.1415;
    double Cdb;
    double Cd_beta;
    if (Mach_n <= 0.8) {
        Cdb = interp2(
            base_drag_SubS_data.data,
            base_drag_SubS_data.row_headers,
            base_drag_SubS_data.col_headers,
            dbd,
            boattailAngle
        );
        Cd_beta = interp3(
            boat_tail_drag_SubS_data.data,
            boat_tail_drag_SubS_data.row_headers,
            boat_tail_drag_SubS_data.col_headers,
            boat_tail_drag_SubS_data.sep_headers,
            dbd,
            boattailAngle,
            Mach_n
        );
    } else if (Mach_n <= 1.3) {
        Cdb = interp3(
            base_drag_TS_data.data,
            base_drag_TS_data.row_headers,
            base_drag_TS_data.col_headers,
            base_drag_TS_data.sep_headers,
            dbd,
            boattailAngle,
            Mach_n
        );
        Cd_beta = interp3(
            boat_tail_drag_TS_data.data,
            boat_tail_drag_TS_data.row_headers,
            boat_tail_drag_TS_data.col_headers,
            boat_tail_drag_TS_data.sep_headers,
            dbd,
            boattailAngle,
            Mach_n
        );
    } else {
        Cdb = interp3(
            base_drag_SupS_data.data,
            base_drag_SupS_data.row_headers,
            base_drag_SupS_data.col_headers,
            base_drag_SupS_data.sep_headers,
            pow(dbd,2),
            boattailAngle,
            Mach_n
        );
        Cd_beta = pow(D / (2 * lad), 2) * interp3(
            boat_tail_drag_SupS_data.data,
            boat_tail_drag_SupS_data.row_headers,
            boat_tail_drag_SupS_data.col_headers,
            boat_tail_drag_SupS_data.sep_headers,
            pow(dbd,2),
            boattailAngle,
            Mach_n
        );
        // ESDU B.S.02.03.02 - boattail drag coefficient (wave drag)
        // Cd_beta = (D / (2 * lad)) ** 2 * getValue3D(dbd**2, boattailAngle, M, "boattailDragSupersonic.csv")
    }
    double F = interp2(
        angle_drag_data.data,
        angle_drag_data.row_headers,
        angle_drag_data.col_headers,
        Mach_n,
        AoA
    );

    double Cdw = 0; // wave drag coefficient ESDU B.S.02.03.01 and B.S.02.03.02
    double Cdwv = 0; // viscous wave drag coeffient 
    double Cd_A = F * (Cdb + Cd_beta); // afterbody drag
    double Cd = Cdp + Cdw + Cd_A ; // coefficent of drag
    // aero_params = Cn, Cm, xcp, Mq, Cd, Cdp, Cdw, Cdwv, F * (Cdb + Cd_beta), Cf;
    // ESDU 02012 for effect of jet
    std::vector<double> aero_params = {Cn, Cm, xcp, Mq, Cd, Cdp, Cdw, Cdwv, Cd_A, Cf};
    return aero_params;
}
