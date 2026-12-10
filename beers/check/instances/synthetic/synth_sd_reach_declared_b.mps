NAME synth_sd_reach_declared_b
ROWS
 N obj
 L Phi
 L Lambda
 L V1
 L V2
 L V3
 L V4
 L A0
 L A1
 L A2
 L X0
 L X1
 L X2
COLUMNS
    a_1 obj 4
    a_1 V1 1
    a_1 A0 -1
    a_2 obj 1
    a_2 V2 1
    a_2 A0 1
    a_2 A1 1
    a_2 A2 1
    a_3 obj 4
    a_3 V3 1
    a_3 A1 -1
    a_4 obj 3
    a_4 V4 1
    a_4 A2 -1
    x_1 Lambda 1
    x_1 A0 -1
    x_2 Lambda 1
    x_2 A1 -1
    x_3 Lambda 1
    x_3 A2 -1
    z_1 obj 1
    z_1 X0 1
    z_1 X1 1
    z_1 X2 1
    MARK0000 'MARKER' 'INTORG'
    y_1 Phi 1
    y_1 V1 1
    y_1 X2 1
    y_2 obj 1
    y_2 Phi 1
    y_2 V2 1
    y_3 Phi 1
    y_3 V3 1
    y_3 X0 -1
    y_4 obj 1
    y_4 Phi 1
    y_4 V4 1
    y_4 X1 1
    MARK0001 'MARKER' 'INTEND'
RHS
    rhs Phi 2
    rhs Lambda 1
    rhs V1 1
    rhs V2 1
    rhs V3 1
    rhs V4 1
    rhs X1 1
    rhs X2 1
BOUNDS
 UP bnd a_1 1
 UP bnd a_2 1
 UP bnd a_3 1
 UP bnd a_4 1
 UP bnd x_1 1
 UP bnd x_2 1
 UP bnd x_3 1
 UP bnd z_1 1
 UP bnd y_1 1
 UP bnd y_2 1
 UP bnd y_3 1
 UP bnd y_4 1
ENDATA
