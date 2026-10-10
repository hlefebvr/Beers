NAME          PRICE2
ROWS
 N  OBJROW
 L  BUDGET
 L  RESOURCE1
 L  RESOURCE2
 L  CAP1
 L  CAP2
 L  CAP3
COLUMNS
    X1        BUDGET         2.0
    X1        CAP1           1.0
    X2        BUDGET         3.0
    X2        CAP2           1.0
    X3        BUDGET         1.0
    X3        CAP3           1.0
    Y1        OBJROW         3.0
    Y1        RESOURCE1      2.0
    Y1        RESOURCE2      1.0
    Y1        CAP1           1.0
    Y2        OBJROW         4.0
    Y2        RESOURCE1      1.0
    Y2        RESOURCE2      4.0
    Y2        CAP2           1.0
    Y3        OBJROW         2.0
    Y3        RESOURCE1      3.0
    Y3        RESOURCE2      2.0
    Y3        CAP3           1.0
RHS
    RHS       BUDGET         2.5
    RHS       RESOURCE1      2.0
    RHS       RESOURCE2      3.0
    RHS       CAP1           1.0
    RHS       CAP2           1.0
    RHS       CAP3           1.0
BOUNDS
 UP BND       X1             1.0
 UP BND       X2             1.0
 UP BND       X3             1.0
 UP BND       Y1             1.0
 UP BND       Y2             1.0
 UP BND       Y3             1.0
ENDATA
