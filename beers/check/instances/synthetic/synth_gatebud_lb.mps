NAME          GBLB
ROWS
 N  OBJROW
 L  CAPH0
 L  CAPT
 L  CAPH1
 L  CAPH2
 L  EDGE0
 L  EDGE1
 L  EDGE2
 L  FBUDGET
 L  LEADBUD
COLUMNS
    MARKER1                 'MARKER'                 'INTORG'
    YH0       LEADBUD        1.0
    YH0       CAPH0          1.0
    YT        LEADBUD        1.0
    YT        CAPT           1.0
    YH1       LEADBUD        1.0
    YH1       CAPH1          1.0
    YH2       LEADBUD        1.0
    YH2       CAPH2          1.0
    MARKER2                 'MARKER'                 'INTEND'
    H0        OBJROW         1.0
    H0        CAPH0          1.0
    H0        EDGE0          1.0
    T         OBJROW         1.0
    T         CAPT           1.0
    T         EDGE0          -1.0
    T         EDGE1          -1.0
    T         EDGE2          -1.0
    H1        OBJROW         1.0
    H1        CAPH1          1.0
    H1        EDGE1          1.0
    H2        OBJROW         1.0
    H2        CAPH2          1.0
    H2        EDGE2          1.0
    G0        EDGE0          -1.0
    G0        FBUDGET        1.0
    G1        EDGE1          -1.0
    G1        FBUDGET        1.0
    G2        EDGE2          -1.0
    G2        FBUDGET        1.0
    C         FBUDGET        1.0
RHS
    RHS       CAPH0          1.0
    RHS       CAPT           1.0
    RHS       CAPH1          1.0
    RHS       CAPH2          1.0
    RHS       EDGE0          0.0
    RHS       EDGE1          0.0
    RHS       EDGE2          0.0
    RHS       FBUDGET        2.0
    RHS       LEADBUD        1.0
BOUNDS
 UP BND       YH0            1.0
 UP BND       YT             1.0
 UP BND       YH1            1.0
 UP BND       YH2            1.0
 UP BND       H0             1.0
 UP BND       T              1.0
 UP BND       H1             1.0
 UP BND       H2             1.0
 UP BND       G0             1.0
 UP BND       G1             1.0
 UP BND       G2             1.0
 LO BND       C              1.0
 UP BND       C              1.0
ENDATA
