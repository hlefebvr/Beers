NAME          UBRELINF
ROWS
 N  OBJROW
 L  T1
 L  T2
 L  T3
 G  T4
 L  UL2
 L  RL
COLUMNS
    X1        T1             1.0
    X1        T3             1.0
    X1        T4             1.0
    X1        RL             1.0
    X2        T1             1.0
    X2        T2             1.0
    X2        T4             1.0
    X3        T2             1.0
    X3        T3             1.0
    X3        T4             1.0
    Z         OBJROW        -1.0
    Z         UL2            1.0
    W         UL2           -1.0
    Y         RL            -1.0
RHS
    RHS       T1             1.0
    RHS       T2             1.0
    RHS       T3             1.0
    RHS       T4             1.6
BOUNDS
 UP BND       X1             1.0
 UP BND       X2             1.0
 UP BND       X3             1.0
 PL BND       Z
 PL BND       W
 PL BND       Y
ENDATA
