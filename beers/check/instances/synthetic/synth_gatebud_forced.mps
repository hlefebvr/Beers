NAME          GBFORCE
ROWS
 N  OBJROW
 L  CAP1
 L  CAP2
 L  CAP3
 L  EDGE2
 L  EDGE3
 L  FBUDGET
 L  FORCE
 L  LEADBUD
COLUMNS
    MARKER1                 'MARKER'                 'INTORG'
    Y1        LEADBUD        1.0
    Y1        CAP1           1.0
    Y1        FORCE          1.0
    Y2        LEADBUD        1.0
    Y2        CAP2           1.0
    Y3        LEADBUD        1.0
    Y3        CAP3           1.0
    MARKER2                 'MARKER'                 'INTEND'
    A1        OBJROW         1.0
    A1        CAP1           1.0
    A1        EDGE2          -1.0
    A2        OBJROW         1.0
    A2        CAP2           1.0
    A2        EDGE2          1.0
    A2        EDGE3          -1.0
    A3        OBJROW         1.0
    A3        CAP3           1.0
    A3        EDGE3          1.0
    G2        EDGE2          -1.0
    G2        FBUDGET        1.0
    G3        EDGE3          -1.0
    G3        FBUDGET        1.0
    C         FBUDGET        1.0
    C         FORCE          -1.0
RHS
    RHS       CAP1           1.0
    RHS       CAP2           1.0
    RHS       CAP3           1.0
    RHS       EDGE2          0.0
    RHS       EDGE3          0.0
    RHS       FBUDGET        1.0
    RHS       FORCE          0.0
    RHS       LEADBUD        1.0
BOUNDS
 UP BND       Y1             1.0
 UP BND       Y2             1.0
 UP BND       Y3             1.0
 UP BND       A1             1.0
 UP BND       A2             1.0
 UP BND       A3             1.0
 UP BND       G2             1.0
 UP BND       G3             1.0
 UP BND       C              1.0
ENDATA
