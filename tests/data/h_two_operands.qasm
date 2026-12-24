OPENQASM 2.0;
qreg q[2];
creg c[2];
h q[0],q[1];   // one operand too many: the reader refuses the statement
measure q -> c;
