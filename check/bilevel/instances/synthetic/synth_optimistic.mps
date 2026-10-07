NAME          SYNTHOPT
ROWS
 N  OBJROW
 L  W1
 L  W2
 L  W3
 L  W4
 L  W5
 L  W6
 L  W7
COLUMNS
    X1        OBJROW         1.0
    X1        W1             1.0
    X2        OBJROW         1.0
    X2        W2             1.0
    X3        OBJROW         1.0
    X3        W3             1.0
    X4        OBJROW         1.0
    X4        W4             1.0
    X6        OBJROW        -1.0
    X6        W6             1.0
    X7        OBJROW         1.0
    X7        W7             1.0
    Y1        OBJROW        -2.0
    Y1        W1             1.0
    Y2        OBJROW        -1.0
    Y2        W2             2.0
    Y3        OBJROW        -1.0
    Y3        W3             1.0
    Y4        W4             1.0
    Y5        OBJROW        -1.0
    Y5        W4             1.0
    Y6        OBJROW        -1.0
    Y6        W5             1.0
    Y7        OBJROW        -1.0
    Y7        W7             1.0
RHS
    RHS       W1             1.0
    RHS       W2             4.0
    RHS       W3             2.0
    RHS       W4             3.0
    RHS       W5            10.0
    RHS       W6             0.5
    RHS       W7             2.0
BOUNDS
 UP BND       X1             2.0
 UP BND       X2             1.0
 UP BND       X3             1.0
 UP BND       X4             1.0
 UP BND       X6             1.0
 UP BND       X7             1.0
 UP BND       Y1             1.0
 PL BND       Y2
 UP BND       Y3             2.0
 UP BND       Y4             5.0
 PL BND       Y5
 UP BND       Y6             5.0
 UP BND       Y7             2.0
ENDATA
