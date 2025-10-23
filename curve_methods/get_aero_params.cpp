#include <iostream>
#include <vector>
#include "interpolator.h"
#include "aero_file_converter.h"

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

    double Re = pow(10, logRe);
    double beta = sqrt(abs(pow(Mach_n, 2) - 1));
    if (Mach_n > 0.8 || Mach_n <= pow(1.36, 0.5)) {
        beta = 0.64;
    } 
    if (beta > 1.0 && beta < 1.001) {
        beta = 1.001;
    }

    DataTable2D normal_force_slope_invicid_data, skin_friction_coeff_data, boundary_layer_disp_thickness_data, normal_force_slope_vortex_data;
    DataTable3D overflow_factor_data, pitch_normal_slope_ratio_data; 

    const std::string invicid = "invicid.csv";
    const std::string overflowFactor = "overflowFactor.csv";
    const std::string skin_friction = "skin_friction.csv";
    const std::string displacemenThickness = "displacemenThickness.csv";
    const std::string momentRatio = "momentRatio.csv";
    const std::string vortexGeneration = "vortexGeneration.csv";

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

    if (!success_1 || !success_2 || !success_3 || !success_4 || !success_5 || !success_6) {
        throw std::exception("CSV data not loaded correctly.");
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

    // Quations used in this ection from ESDU 89014
    double AoA_rad = AoA * 3.1415 / 180.0;
    double Cn = Cna * sin(AoA_rad) * cos(AoA_rad) - (2 / 3.1415) * ld * Cpl * Cnc; // Normal force coefficient
    double Cm0 = Cm0a * sin(AoA_rad) * cos(AoA_rad) - (2 / 3.1415) * pow(ld,2) * Cpl * Ccl * Cnc;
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

    double Mq =; // pitch dampening derivative
    double Cd =; // coefficent of drag
    double Cdp =; // profile drag coefficent 
    double Cdw =; // wave drag coefficient 
    double Cdwv =; // viscous wave drag coeffient 
    double Da = F * (Cdb + Cd_beta); // afterbody drag
    double Cf =; // skin friction coefficient

    // aero_params = Cn, Cm, xcp, Mq, Cd, Cdp, Cdw, Cdwv, F * (Cdb + Cd_beta), Cf;
    std::vector<double> aero_params = {Cn, Cm, xcp, Mq, Cd, Cdp, Cdw, Cdwv, Da, Cf}
    return aero_params
}

def getAeroParams(M, alpha, logR, Rocket):
    """Gets aero parameters of the rocket (force and moment)
    M:      M number
    alpha:  angle of attack in degrees
    T:      temperature in K
    a:      speed of sound in m/s
    xm:     distance from the nose to pitch axis
    Rocket: rocket object used to get the geometry

    outputs:
    Cn:     normal force coefficient
    Cm:     pitching moment coefficient
    xcp:    center of pressure in m from the nose cone tip
    Mq:     pitch damping derivative"""

    (
        Cvf,
        Cpl,
        Ccl,
        lfd,
        lcd,
        lad,
        dbd,
        L,
        D,
        sweep,
        rcd,
        tcd,
        spand,
        gapd,
        led,
        ld,
        xm,
        xml,
    ) = Rocket.getGeoParams()

    Re = 10**logR
    beta = abs(M**2 - 1) ** 0.5

    if M >= 0.8 or M <= 1.36**0.5:
        beta = 0.64  # avoid singularities
    if beta >= 1 and beta <= 1.001:
        beta = 1.001  # avoid singularities

    # interpolating from ESDU 89008
    Cna_l = getValue2D(M, lfd, "inviscid.csv")
    k = getValue3D(lfd, lcd, M, "overflowFactor.csv")
    CmCn = getValue3D(lfd, lcd, M, "momentRatio.csv")
    dStarL = 0.001 * getValue2D(M, logR, "displacementThickness.csv")
    Cf = 0.001 * getValue2D(M, logR, "skinFriction.csv")

    # force and moment coefficient calculations from ESDU 89008
    delta_CmCn = (Cvf - 0.54) * lfd
    delta_Cna_d = 8 * dStarL * ld
    delta_Cna_f = 4 * Cf * ld
    Cna = k * Cna_l + delta_Cna_d + delta_Cna_f
    delta_Cm0a_d = -4 * dStarL * ld**2
    delta_Cm0a_f = -2 * Cf * ld**2
    Cm0a = k * Cna_l * (CmCn + delta_CmCn) + delta_Cm0a_d + delta_Cm0a_f  # about the nose

    # Cnc from ESDU 89014
    Cnc = getValue2D(M, alpha, "vortexGeneration.csv")

    # convert coefficients to forces and moments using ESDU 89014
    alpha = radians(alpha)
    Cn = Cna * sin(alpha) * cos(alpha) + 4 / pi * ld * Cpl * Cnc
    Cm0 = Cm0a * sin(alpha) * cos(alpha) - 2 / pi * ld**2 * Cpl * Ccl * Cnc
    Cma = Cna * (xml * ld) + Cm0a
    Cm = Cn * (xml * ld) + Cm0  # pitching moment about midpoint

    # modifications due to boattail, from ESDU 87033
    A = -1.3 * lad + 6.35 * lad - 7.85
    if M >= 0 and M < 1:
        delta_Cna = -2 * (1 - dbd**2)
    else:
        delta_Cna = -(0.6 + 1.4 * exp(A * (M - 1) ** 0.8)) * (1 - dbd**2)
    delta_Cdc = -(2 + tanh(1.5 * M * sin(alpha) - 2.4)) * lad * (1 - dbd)
    delta_Cn = delta_Cna * sin(alpha) * cos(alpha) * (1 - (sin(alpha) ** 0.6)) + delta_Cdc * (sin(alpha) ** 2)
    Cn += delta_Cn
    # we dont modify Cm as the fins affect it instead (trust ESDU)
    if alpha == 0:  # avoid division by zero
        Cm = 0
        xcp = -Cm0a / Cna
    else:
        xcp = xml * ld - Cm / Cn

    # get fin parameters (ESDU 91004 Appendix)
    lam = tcd / rcd
    sf = 0.5 * (tcd + rcd) * (spand - gapd)  # * D^2
    AR = (spand - gapd) ** 2 / sf
    back = AR * tan(radians(sweep))  # distance swept back at mid-chord
    betaAR = beta**0.5 * AR

    # get fin lift-curve slope etc. from ESDU 70011/70012
    if M <= 1:
        Cna_fin = AR * getValue3D(back, betaAR, lam, "finSubsonic.csv")
        xOverC = getValue3D(lam, betaAR, back, "finCentreSubsonic.csv")
    else:
        Cna_fin = AR * getValue3D(back, betaAR, lam, "finSupersonic.csv")
        xOverC = getValue3D(lam, betaAR - back, back, "finCentreSupersonic.csv")
    xOverD = xOverC * rcd / (2 * (1 + lam + lam**2)) * (3 * (1 + lam))  # TODO: check this?
    xfl = (led + xOverD) / ld  # distance from nose to x_ac

    # fin interference (this bit is really annoying - see ESDU S.01.03.01)
    r = 0.5 * D
    s = spand * D / 2
    Kwb = (
        (2 / pi)
        * (
            (1 + r**4 / s**4) * (0.5 * arctan(0.5 * (s / r - r / s)) + pi / 4)
            - (r**2 / s**2) * ((s / r - r / s) + 2 * arctan(r / s))
        )
        / (1 - r / s) ** 2
    )
    # the following is used to determine the shocks on the fin
    shockParam = AR * beta**0.5 * (1 + lam) * (tan(radians(sweep)) + 1)
    if shockParam < 4:
        # this is the subsonic case, there is only one equation
        Kbw = (1 + r / s) ** 2 - Kwb
    else:
        # define a load of dimensionless parameters to make the equation simpler
        pB = beta**-0.5 / tan(radians(sweep))  # B
        pD = 2 * r * beta**0.5 / (rcd * D)  # D
        pP = (ld - rcd - led) * D / (2 * rcd * beta**0.5)  # P
        pP = min(pP, 1)  # P is limited to 1
        pR = pP + 1 / pD  # R
        # subsonic LE (B < 1)
        if pB < 1:
            if pR < 1:
                Kbw = ((16 * pB**0.5 * pD) / (pi * (pB + 1))) * (
                    ((pB**1.5 / (pD**2 * (1 + pB))) * (((pB + (1 + pB) * pP * pD) / pB) ** 0.5) - 2)
                    - (pB / (1 + pB)) * pD**-0.5 * (pB * pR + pP) ** 1.5
                    + pB * (1 + pB) * pR**2 * arctan(1 / (pD * (pB * pR + pP))) ** 0.5
                )
            else:  # what even is this lol
                Kbw = ((16 * pB**0.5 * pD) / (pi * (pB + 1))) * (
                    ((pB**1.5 / (pD**2 * (1 + pB))) * (((pB + (1 + pB) * pP * pD) / pB) ** 0.5) - 2)
                    - (pB / (1 + pB)) * pD**-0.5 * (pB * pR + pP) ** 1.5
                    + pB * (1 + pB) * pR**2 * arctan(1 / (pD * (pB * pR + pP))) ** 0.5
                ) + ((16 * pB**0.5 * pD) / (pi * (pB + 1))) * (
                    ((pB * pR + 1) * ((pR - 1) * (pB * pR + 1)) ** 0.5)
                    - (pB + 1) / (pB**0.5) * arctanh((pB * pR - pB) / (pB * pR + 1)) ** 0.5
                    - pB * (1 + pB) * pR**2 * arctan((pR - 1) / (pB * pR + 1)) ** 0.5
                )
        else:  # supersonic LE (B > 1)
            if pR < 1:
                Kbw = (
                    (8 * pD)
                    / (pi * (pB**2 - 1) ** 0.5)
                    * (
                        (-pB / (1 + pB)) * (pB * pR + pP) ** 2 * arccos((pR + pB * pP) / (pB * pR + pP))
                        + ((pB * (pB**2 - 1) ** 0.5) / (pD**2 * (1 + pB))) * ((1 + 2 * pP * pD) ** 0.5 - 1)
                        - (pB**2) / (pD**2 * (1 + pB)) * arccos(1 / pB)
                        + (pB * pR**2 * (pB**2 - 1) ** 0.5 * arccos(pP / pR))
                    )
                )
            else:
                Kbw = (
                    (8 * pD)
                    / (pi * (pB**2 - 1) ** 0.5)
                    * (
                        (-pB / (1 + pB)) * (pB * pR + pP) ** 2 * arccos((pR + pB * pP) / (pB * pR + pP))
                        + ((pB * (pB**2 - 1) ** 0.5) / (pD**2 * (1 + pB))) * ((1 + 2 * pP * pD) ** 0.5 - 1)
                        - (pB**2) / (pD**2 * (1 + pB)) * arccos(1 / pB)
                        + (pB * pR**2 * (pB**2 - 1) ** 0.5 * arccos(pP / pR))
                    )
                ) + ((8 * pD) / (pi * (pB**2 - 1) ** 0.5)) * (
                    (pB * pR + 1) ** 2 * arccos((pR + pB) / (pB * pR + 1))
                    - (pB**2 - 1) ** 0.5 * arccosh(pR)
                    + pB * pR**2 * (pB**2 - 1) ** 0.5 * (arcsin(1 / pR) - pi / 2)
                )
    # convert to the correct form
    Kbw /= beta * Cna_fin * (1 + lam) * (s / r - 1)

    # now we need pitch damping derivatives, from ESDU 91004
    xcl = xml  # TODO: distance of volume centroid from the nose tip
    # F1 = getValue2D(M, xml, "f1.csv")  # TODO: I literally made the subsonic numbers up
    # F2 = (1.045 * ld**2 - 0.438 * ld + 8.726) / (ld**2 - 1.009 * ld + 12.71)
    MqPlusMwdot = -Cna * (1 - xml) ** 2 * ld**2  # use F1*F2-xml if we consider boattail effects
    Mwdot = Cma * ((Cvf * (xcl - xml) * ld) / ((1 - xml) * dbd**2 - Cvf))

    # now incorporate the fin effects
    Sf = (tcd + rcd) * (spand - gapd) * D**2 / 4
    Sref = pi * D**2 / 4
    Mq = MqPlusMwdot - Mwdot - Cna_fin * (Kwb + Kbw) * (Sf / Sref) * (xfl - xml) ** 2 * ld**2

    # drag
    # calculation of Cdp (profile drag coefficient) - applies for small incidence too (<3deg)
    # profile drag equations from ESDU 78019

    # some nice geometry stuff
    # Cv is the ratio of the volumes of the rocket and its enclosing cylinder
    # Cs is the ratio of the surface area of the rocket to the surface area of its enclosing cylinder
    Cva = 1 / 3 * (1 + dbd + dbd**2)
    Cv = lcd / (ld + lad) + Cva * (lad / (ld + lad)) + Cvf * (lfd / (ld + lad))
    Csa = 0.5 * (1 + dbd) * (1 + 0.25 * ((1 - dbd) / lad) ** 2) ** 0.5
    Csf = (0.2642 * lfd**-2 + 0.6343 * lfd**-1 + 2.214) / (lfd**-1 + 3.402)
    Cs = lcd / (ld + lad) + Csa * (lad / (ld + lad)) + Csf * (lfd / (ld + lad))

    if M == 0:
        Fm1 = 0.1011
    else:
        Fm1 = 0.18 * M**2 / (arctan(0.4219 * M)) ** 2
    Fm2 = (1 + 0.178 * M**2) ** -0.702 / Fm1
    B = 2.62105 - 0.0042167 * log10(Fm2 * Re)
    Cf0 = 0.455 / (Fm1 * (log10(Fm2 * Re)) ** B)
    lfOverL = lfd / ld

    # skin friction stuff
    xtrOverL = 0.95 * lfOverL  # transition to turbulent flow, distance from nose divided by rocket length
    F1 = 41.1463 * Re**-0.377849
    g = 0.71916 - 0.0164 * log10(Re)
    h = 0.66584 + 0.02307 * log10(Re)
    F2 = 1.1669 * log10(Re) ** -3.0336 - 0.001487
    Cf = Cf0 * ((1 - xtrOverL + F1 * xtrOverL**g) ** h - F2)

    # other conversion factors
    Ktr = 1 + 0.36 * xtrOverL - 3.3 * xtrOverL**3
    b = lfOverL * (1 - Cvf)
    Fm = 1.5 * M**2 * (1 + 1.5 * M**4)
    if b < 0.03:
        Fb = 0
    elif b < 0.15:
        Fb = 0.0924 / b + 0.725 * b + 12.2 * b**2
    else:
        Fb = 1
    Km = 1 + Fm * Fb * (1 / ld) ** 2

    # final calculations
    CdV_fins = 0
    CdV_nose = Cf * Ktr * Km * 3.764 * ((1 / ld) ** (-1 / 3) + 1.75 * (1 / ld) ** (7 / 6) + 3.48 * (1 / ld) ** (8 / 3))
    CdV = CdV_nose + CdV_fins
    Cdp = CdV * (Cv ** (2 / 3) / (2 * (2 * pi * ld) ** (1 / 3) * Cs))

    # look at B.S.02.03.01 (very important!)

    # TODO: look at ESDU 76033/78041/79022 to add base drag
    boattailAngle = degrees(arctan2(1 - dbd, 2))
    if M <= 0.8:
        # Subsonic base drag - ESDU 76033
        Cdb = getValue2D(dbd, boattailAngle, "baseDragSubsonic.csv")
        Cd_beta = getValue3D(dbd, boattailAngle, M, "boattailDragSubsonic.csv")
    elif M <= 1.3:
        # Transonic base drag - ESDU 78041
        Cdb = getValue3D(dbd, boattailAngle, M, "baseDragTransonic.csv")
        Cd_beta = getValue3D(dbd, boattailAngle, M, "boattailDragTransonic.csv")
    else:
        # Supersonic base drag - ESDU 79022
        Cdb = getValue3D(dbd**2, boattailAngle, M, "baseDragSupersonic.csv")
        # ESDU B.S.02.03.02 - boattail drag coefficient (wave drag)
        Cd_beta = (D / (2 * lad)) ** 2 * getValue3D(dbd**2, boattailAngle, M, "boattailDragSupersonic.csv")

    F = getValue2D(M, alpha, "angleDrag.csv")  # angle of attack effect on base drag
    # TODO: Use ESDU 02012 for the effect of the jet - ignore this until we can get exhaust temperature and pressure

    Cdw = 0  # wave drag - use ESDU B.S.02.03.01
    Cdwv = 0  # viscous form drag?
    Cd = Cdp + Cdw + Cdwv + F * (Cdb + Cd_beta) + Cf

    return Cn, Cm, xcp, Mq, Cd, Cdp, Cdw, Cdwv, F * (Cdb + Cd_beta), Cf
