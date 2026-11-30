NAME          SDJOINT
ROWS
 N  OBJROW
 L  CAP0
 L  CAP1
 L  CAP2
 L  CAP3
 L  CAP4
 L  CAP5
 L  CAP6
 L  E2_0
 L  E2_3
 L  E6_0
 L  E3_5
 L  E0_4
 L  E2_6
 L  E0_5
 L  E3_6
 L  E2_1
 L  E0_6
 L  E2_4
 L  E4_5
 L  E0_1
 L  FBUDGET
 L  LEADBUD
COLUMNS
    MARKER1                 'MARKER'                 'INTORG'
    Y0        LEADBUD        1.0
    Y0        CAP0           1.0
    Y1        LEADBUD        1.0
    Y1        CAP1           1.0
    Y2        LEADBUD        1.0
    Y2        CAP2           1.0
    Y3        LEADBUD        1.0
    Y3        CAP3           1.0
    Y4        LEADBUD        1.0
    Y4        CAP4           1.0
    Y5        LEADBUD        1.0
    Y5        CAP5           1.0
    Y6        LEADBUD        1.0
    Y6        CAP6           1.0
    MARKER2                 'MARKER'                 'INTEND'
    A0        OBJROW         3.0
    A0        CAP0           1.0
    A0        E2_0           1.0
    A0        E6_0           1.0
    A0        E0_4           -1.0
    A0        E0_5           -1.0
    A0        E0_6           -1.0
    A0        E0_1           -1.0
    A1        OBJROW         1.0
    A1        CAP1           1.0
    A1        E2_1           1.0
    A1        E0_1           1.0
    A2        OBJROW         1.0
    A2        CAP2           1.0
    A2        E2_0           -1.0
    A2        E2_3           -1.0
    A2        E2_6           -1.0
    A2        E2_1           -1.0
    A2        E2_4           -1.0
    A3        OBJROW         1.0
    A3        CAP3           1.0
    A3        E2_3           1.0
    A3        E3_5           -1.0
    A3        E3_6           -1.0
    A4        OBJROW         1.0
    A4        CAP4           1.0
    A4        E0_4           1.0
    A4        E2_4           1.0
    A4        E4_5           -1.0
    A5        OBJROW         2.0
    A5        CAP5           1.0
    A5        E3_5           1.0
    A5        E0_5           1.0
    A5        E4_5           1.0
    A6        OBJROW         2.0
    A6        CAP6           1.0
    A6        E6_0           -1.0
    A6        E2_6           1.0
    A6        E3_6           1.0
    A6        E0_6           1.0
    G0        E2_0           -1.0
    G0        FBUDGET        1.0
    G1        E2_3           -1.0
    G1        FBUDGET        1.0
    G2        E6_0           -1.0
    G2        FBUDGET        1.0
    G3        E3_5           -1.0
    G3        FBUDGET        1.0
    G4        E0_4           -1.0
    G4        FBUDGET        1.0
    G5        E2_6           -1.0
    G5        FBUDGET        1.0
    G6        E0_5           -1.0
    G6        FBUDGET        1.0
    G7        E3_6           -1.0
    G7        FBUDGET        1.0
    G8        E2_1           -1.0
    G8        FBUDGET        1.0
    G9        E0_6           -1.0
    G9        FBUDGET        1.0
    G10       E2_4           -1.0
    G10       FBUDGET        1.0
    G11       E4_5           -1.0
    G11       FBUDGET        1.0
    G12       E0_1           -1.0
    G12       FBUDGET        1.0
RHS
    RHS       CAP0           1.0
    RHS       CAP1           1.0
    RHS       CAP2           1.0
    RHS       CAP3           1.0
    RHS       CAP4           1.0
    RHS       CAP5           1.0
    RHS       CAP6           1.0
    RHS       E2_0           0.0
    RHS       E2_3           0.0
    RHS       E6_0           0.0
    RHS       E3_5           0.0
    RHS       E0_4           0.0
    RHS       E2_6           0.0
    RHS       E0_5           0.0
    RHS       E3_6           0.0
    RHS       E2_1           0.0
    RHS       E0_6           0.0
    RHS       E2_4           0.0
    RHS       E4_5           0.0
    RHS       E0_1           0.0
    RHS       FBUDGET        1.0
    RHS       LEADBUD        5
BOUNDS
 UP BND       Y0            1.0
 UP BND       Y1            1.0
 UP BND       Y2            1.0
 UP BND       Y3            1.0
 UP BND       Y4            1.0
 UP BND       Y5            1.0
 UP BND       Y6            1.0
 UP BND       A0            1.0
 UP BND       A1            1.0
 UP BND       A2            1.0
 UP BND       A3            1.0
 UP BND       A4            1.0
 UP BND       A5            1.0
 UP BND       A6            1.0
 UP BND       G0            2.0
 UP BND       G1            1.0
 UP BND       G2            1.0
 UP BND       G3            1.0
 UP BND       G4            2.0
 UP BND       G5            2.0
 UP BND       G6            2.0
 UP BND       G7            1.0
 UP BND       G8            1.0
 UP BND       G9            1.0
 UP BND       G10           1.0
 UP BND       G11           1.0
 UP BND       G12           1.0
ENDATA
