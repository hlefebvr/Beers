NAME          UBINF
ROWS
 N  OBJROW
 L  UL1
 L  UL2
 L  RL
COLUMNS
    X         UL1            1.0
    X         RL             1.0
    Z         OBJROW        -1.0
    Z         UL2            1.0
    W         UL2           -1.0
    Y         UL1           -1.0
    Y         RL            -1.0
RHS
    RHS       UL1           -1.0
BOUNDS
 UP BND       X              1.0
 PL BND       Z
 PL BND       W
 PL BND       Y
ENDATA
