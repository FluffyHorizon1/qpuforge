OPENQASM 2.0;
include "qelib1.inc";
// q[0] is measured, reset and used again: no state fidelity is given for such a circuit
qreg q[2];
creg c[2];
x q[0];
measure q[0] -> c[0];
reset q[0];
cx q[0],q[1];
measure q[1] -> c[1];
