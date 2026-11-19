NAME          SYNTHULF
ROWS
 N  OBJROW
 L  U1
 L  U2
 L  RL
COLUMNS
    XP        OBJROW         1.0
    XP        U1             1.0
    XP        U2             1.0
    XQ        OBJROW         2.0
    XQ        U1             1.0
    XQ        U2             2.0
    XC        OBJROW        -1.0
    XC        RL             1.0
    Y1        OBJROW        -1.0
    Y1        RL             1.0
RHS
    RHS       U1             3.0
    RHS       U2             4.0
    RHS       RL             4.0
BOUNDS
 UP BND       XP             5.0
 UP BND       XQ             5.0
 UP BND       XC             3.0
 UP BND       Y1             5.0
ENDATA
