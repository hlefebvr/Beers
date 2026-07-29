NAME          CGRAPH
ROWS
 N  OBJROW
 L  CONF12
 L  CONF13
 L  CONF14
 L  FIXED23
 L  LEADBUD
COLUMNS
    MARKER1                 'MARKER'                 'INTORG'
    W12       LEADBUD        1.0
    W12       CONF12         1.0
    W13       LEADBUD        1.0
    W13       CONF13         1.0
    W14       LEADBUD        1.0
    W14       CONF14         1.0
    MARKER2                 'MARKER'                 'INTEND'
    X1        OBJROW         1.0
    X1        CONF12         1.0
    X1        CONF13         1.0
    X1        CONF14         1.0
    X2        OBJROW         1.0
    X2        CONF12         1.0
    X2        FIXED23        1.0
    X3        OBJROW         1.0
    X3        CONF13         1.0
    X3        FIXED23        1.0
    X4        OBJROW         1.0
    X4        CONF14         1.0
RHS
    RHS       CONF12         2.0
    RHS       CONF13         2.0
    RHS       CONF14         2.0
    RHS       FIXED23        1.0
    RHS       LEADBUD        1.0
BOUNDS
 UP BND       W12            1.0
 UP BND       W13            1.0
 UP BND       W14            1.0
 UP BND       X1             1.0
 UP BND       X2             1.0
 UP BND       X3             1.0
 UP BND       X4             1.0
ENDATA
