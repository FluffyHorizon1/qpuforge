// qpuforge — circuit IR, OpenQASM 2.0 reader, benchmark circuit builders
#pragma once
#include "core.hpp"
#include <cctype>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>

namespace qpuforge {

// Enumerator values are kept stable across releases: new ops are appended at the end (RESET was added in 0.3).
enum class Op { U, CX, CZ, SWAP, CP, CCX, MEASURE, BARRIER,
                // native (physical) ops produced by the compiler
                RZ, SX, X,
                // mid-circuit reset to |0> (0.3)
                RESET };

struct Gate {
    Op op{Op::U};
    std::vector<int> q;     // qubits (logical before compile, physical after)
    M2 u{};                 // for Op::U
    double theta{0};        // for RZ / CP
    int cbit{-1};           // for MEASURE
    std::string name;
};

struct Circuit {
    int n{0};               // qubits
    int nclbits{0};
    std::vector<Gate> gates;
    std::string name{"circuit"};

    void u(int q, const M2& m, const std::string& nm = "u") { gates.push_back({Op::U, {q}, m, 0, -1, nm}); }
    void h(int q) { u(q, ::qpuforge::gates::H(), "h"); }
    void x(int q) { u(q, ::qpuforge::gates::X(), "x"); }
    void cx(int c, int t) { gates.push_back({Op::CX, {c, t}, {}, 0, -1, "cx"}); }
    void cz(int a, int b) { gates.push_back({Op::CZ, {a, b}, {}, 0, -1, "cz"}); }
    void cp(int a, int b, double l) { gates.push_back({Op::CP, {a, b}, {}, l, -1, "cp"}); }
    void swap(int a, int b) { gates.push_back({Op::SWAP, {a, b}, {}, 0, -1, "swap"}); }
    void measure(int q, int c) { gates.push_back({Op::MEASURE, {q}, {}, 0, c, "measure"}); nclbits = std::max(nclbits, c + 1); }
    void measure_all() { for (int i = 0; i < n; ++i) measure(i, i); }
    void reset(int q) { gates.push_back({Op::RESET, {q}, {}, 0, -1, "reset"}); }
};

// Throws std::runtime_error if a gate does not fit its circuit: the op is a logical one (not RZ, SX or X, which belong to
// compiled programs) and takes a fixed number of qubits (a barrier any number), which are different qubits of the circuit, a
// measurement writes a classical bit of the circuit, angles and matrices are finite, and the matrix of a one-qubit gate is
// unitary to 1e-3 (so 0.707 may stand for 1/sqrt(2)).
inline void check_circuit(const Circuit& C) {
    if (C.n < 0 || C.nclbits < 0) throw std::runtime_error("circuit: a negative number of qubits or classical bits");
    const auto finite = [](const cplx& z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); };
    std::vector<int> sorted;   // the qubits of a barrier
    for (const auto& g : C.gates) {
        const auto refuse = [&](const std::string& what) { throw std::runtime_error("circuit: gate '" + g.name + "' " + what); };
        const auto of = [](int k, int n) { return std::to_string(k) + ", the circuit has " + std::to_string(n) + " (numbered from 0)"; };
        std::size_t need = 1;
        switch (g.op) {
        case Op::U: case Op::MEASURE: case Op::RESET: break;
        case Op::CX: case Op::CZ: case Op::SWAP: case Op::CP: need = 2; break;
        case Op::CCX: need = 3; break;
        case Op::BARRIER: need = g.q.size(); break;
        default: refuse("is not a logical operation (Op " + std::to_string(int(g.op)) + ")");
        }
        if (g.q.size() != need) refuse("takes " + std::to_string(need) + (need == 1 ? " qubit" : " qubits") + ", got " + std::to_string(g.q.size()));
        for (int q : g.q) if (q < 0 || q >= C.n) refuse("acts on qubit " + of(q, C.n));
        const auto twice = [&](int q) { refuse("acts on qubit " + std::to_string(q) + " twice"); };
        if (g.op == Op::BARRIER) {   // can list every qubit: comparing all pairs would take long
            sorted = g.q;
            std::sort(sorted.begin(), sorted.end());
            const auto same = std::adjacent_find(sorted.begin(), sorted.end());
            if (same != sorted.end()) twice(*same);
        } else {
            for (std::size_t i = 1; i < need; ++i) for (std::size_t j = 0; j < i; ++j) if (g.q[i] == g.q[j]) twice(g.q[i]);
        }
        if (g.op == Op::MEASURE && (g.cbit < 0 || g.cbit >= C.nclbits)) refuse("writes classical bit " + of(g.cbit, C.nclbits));
        if (!std::isfinite(g.theta) || !finite(g.u.a) || !finite(g.u.b) || !finite(g.u.c) || !finite(g.u.d)) refuse("has an angle or a matrix that is not finite");
        if (g.op == Op::U) {   // the entries of U^+U - 1
            const double aa = std::norm(g.u.a) + std::norm(g.u.c) - 1, bb = std::norm(g.u.b) + std::norm(g.u.d) - 1, ab = std::abs(std::conj(g.u.a) * g.u.b + std::conj(g.u.c) * g.u.d);
            if (!(std::abs(aa) <= 1e-3 && std::abs(bb) <= 1e-3 && ab <= 1e-3)) refuse("has a matrix that is not unitary");
        }
    }
}

// ------------------------------------------------------------------ OpenQASM 2.0 (common subset)
namespace qasm_detail {
// A piece of the file as a message quotes it: on one line, control characters as '?', cut to 80 characters.
inline std::string shown(const std::string& x) {
    std::string text;
    for (char c : x) {
        if (!std::isspace(static_cast<unsigned char>(c))) text += std::iscntrl(static_cast<unsigned char>(c)) ? '?' : c;
        else if (!text.empty() && text.back() != ' ') text += ' ';
    }
    return text.size() > 80 ? text.substr(0, 77) + "..." : text;
}
// Refuses the statement st: the message ends with its text. A statement over several lines is most often two that lack a ';'.
[[noreturn]] inline void refuse(const std::string& why, const std::string& st) {
    throw std::runtime_error("qasm: " + why + " in '" + shown(st) + "'" + (st.find_first_of("\r\n") == std::string::npos ? "" : " (a ';' missing?)"));
}
struct Expr {   // tiny recursive-descent evaluator of a parameter of the statement st: numbers, pi, + - * / ^, parentheses, unary minus
    const std::string& s; const std::string& st; std::size_t i{0};
    Expr(const std::string& parameter, const std::string& statement) : s(parameter), st(statement) {
        if (s.size() > 1000) refuse("parameter longer than 1000 characters", st);
    }
    [[noreturn]] void bad() const { refuse("cannot read the parameter '" + shown(s) + "'", st); }
    void ws() { while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i; }
    double parse() { double v = sum(); ws(); if (i != s.size()) bad(); return v; }
    double sum() { double v = prod(); for (;;) { ws(); if (i < s.size() && s[i] == '+') { ++i; v += prod(); } else if (i < s.size() && s[i] == '-') { ++i; v -= prod(); } else return v; } }
    double prod() { double v = unary(); for (;;) { ws(); if (i < s.size() && s[i] == '*') { ++i; v *= unary(); } else if (i < s.size() && s[i] == '/') { ++i; v /= unary(); } else return v; } }
    double unary() { ws(); if (i < s.size() && s[i] == '-') { ++i; return -unary(); } if (i < s.size() && s[i] == '+') { ++i; return unary(); } return power(); }   // -a^b is -(a^b)
    double power() { double v = atom(); ws(); if (i < s.size() && s[i] == '^') { ++i; v = std::pow(v, unary()); } return v; }   // a^b^c is a^(b^c), and b can have a sign
    double atom() {
        ws();
        if (i < s.size() && s[i] == '(') { ++i; double v = sum(); ws(); if (i >= s.size() || s[i] != ')') bad(); ++i; return v; }
        if (s.compare(i, 2, "pi") == 0) { i += 2; return PI; }
        const char* from = s.c_str() + i; char* to = nullptr;
        const double v = std::strtod(from, &to);
        const std::string number(from, std::size_t(to - from));
        if (number.empty() || number.find_first_of("xXnN") != std::string::npos) bad();   // strtod also reads 0x10, nan and inf
        i += number.size();
        return v;
    }
};
inline std::string trim(const std::string& x) {
    std::size_t a = 0, b = x.size();
    while (a < b && std::isspace(static_cast<unsigned char>(x[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(x[b - 1]))) --b;
    return x.substr(a, b - a);
}
inline std::vector<std::string> split(const std::string& x, char sep) {
    std::vector<std::string> out; std::string cur; int depth = 0;
    for (char c : x) {
        if (c == '(') ++depth; else if (c == ')') --depth;
        if (c == sep && depth == 0) { out.push_back(trim(cur)); cur.clear(); } else cur += c;
    }
    if (!trim(cur).empty() || !out.empty()) out.push_back(trim(cur));   // "a," has a second, empty part
    return out;
}
// The letters, digits and underscores that x starts with.
inline std::string leading_word(const std::string& x) {
    std::size_t k = 0;
    while (k < x.size() && (std::isalnum(static_cast<unsigned char>(x[k])) || x[k] == '_')) ++k;
    return x.substr(0, k);
}
// The number of "name[number]", with the '[' at lb: digits, white space around them, and nothing after the ']'. -1 if it is
// anything else; a number of more than nine digits is larger than every register.
inline int bracketed(const std::string& x, std::size_t lb) {
    const auto rb = x.find(']', lb);
    if (rb == std::string::npos || rb + 1 != x.size()) return -1;
    const std::string num = trim(x.substr(lb + 1, rb - lb - 1));
    if (num.empty() || num.find_first_not_of("0123456789") != std::string::npos) return -1;
    return num.size() > 9 ? 1000000000 : std::stoi(num);
}
// The gates that the reader knows, with the qubits and parameters that each takes; nullptr for any other name.
struct GateShape { const char* name; int qubits, params; };
inline const GateShape* gate_shape(const std::string& name) {
    static const GateShape shapes[] = {
        {"id", 1, 0}, {"i", 1, 0}, {"x", 1, 0}, {"y", 1, 0}, {"z", 1, 0}, {"h", 1, 0}, {"s", 1, 0}, {"sdg", 1, 0}, {"t", 1, 0}, {"tdg", 1, 0},
        {"sx", 1, 0}, {"sxdg", 1, 0}, {"rx", 1, 1}, {"ry", 1, 1}, {"rz", 1, 1}, {"p", 1, 1}, {"u1", 1, 1}, {"u2", 1, 2}, {"u3", 1, 3}, {"u", 1, 3},
        {"U", 1, 3}, {"cx", 2, 0}, {"CX", 2, 0}, {"cz", 2, 0}, {"swap", 2, 0}, {"cp", 2, 1}, {"cu1", 2, 1}, {"ccx", 3, 0}};
    for (const auto& s : shapes) if (name == s.name) return &s;
    return nullptr;
}
} // namespace qasm_detail

// Reads a subset of OpenQASM 2.0: the header (may be left out), include "qelib1.inc" (skipped: its gates are built in), qreg,
// creg, the gates of qasm_detail::gate_shape (id makes no gate and takes no time), measure, reset, barrier (which the
// compiler ignores) and // comments. Parameters are numbers and pi with + - * / ^ and parentheses, no functions. Anything
// else, and a statement that cannot be read in full, is refused: std::runtime_error with the text of the statement. So is
// one that would bring the circuit beyond max_gates gates, before it is expanded. Everything else that the reader does takes
// a time in proportion to the length of the text.
inline Circuit parse_qasm(const std::string& text, std::size_t max_gates = 10000000) {
    using namespace qasm_detail;
    constexpr int kMaxBits = 1000000;   // per kind, all registers together
    using Bits = std::pair<int, int>;   // the first one and their number
    Circuit C; C.name = "qasm";
    std::map<std::string, Bits> qregs, cregs;
    // strip a byte-order mark and the comments, which end with the line (LF, CR LF or CR)
    std::string src;
    bool comment = false;
    for (std::size_t k = text.compare(0, 3, "\xEF\xBB\xBF") == 0 ? 3 : 0; k < text.size(); ++k) {
        if (text[k] == '\n' || text[k] == '\r') comment = false;
        else if (text.compare(k, 2, "//") == 0) comment = true;
        if (!comment) src += text[k];
    }
    std::string st;   // the current statement
    auto resolve = [&](const std::string& arg, const std::map<std::string, Bits>& regs) -> Bits {   // a register, or one bit of it
        const auto lb = arg.find('[');
        const std::string name = trim(arg.substr(0, lb));
        auto it = regs.find(name);
        if (it == regs.end()) {
            if (name.empty()) refuse("empty operand", st);
            if (qregs.count(name) + cregs.count(name) > 0) refuse("'" + name + "' is a " + (&regs == &qregs ? "classical" : "quantum") + " register,", st);
            refuse("unknown register '" + shown(name) + "'", st);
        }
        if (lb == std::string::npos) return it->second;
        const int idx = bracketed(arg, lb);
        if (idx < 0) refuse("'" + shown(arg) + "' is not name[number]", st);
        if (idx >= it->second.second) refuse("index out of range: " + shown(arg), st);
        return {it->second.first + idx, 1};
    };
    const auto room_for = [&](int gates) {   // of the current statement
        if (std::size_t(gates) > max_gates - C.gates.size()) refuse("more than " + std::to_string(max_gates) + " gates in all,", st);
    };
    std::size_t start = 0;
    while (true) {
        const auto semi = src.find(';', start);
        st = trim(src.substr(start, semi == std::string::npos ? semi : semi - start));
        if (semi == std::string::npos) {
            if (!st.empty()) throw std::runtime_error("qasm: missing ';' after the last statement, '" + shown(st) + "'");
            break;
        }
        start = semi + 1;
        if (st.empty()) continue;
        const std::string name = leading_word(st), body = trim(st.substr(name.size()));
        if (name == "OPENQASM") {
            if (body != "2.0") refuse("expected OPENQASM 2.0", st);
            continue;
        }
        if (name == "include") {
            if (body != "\"qelib1.inc\"") refuse("expected include \"qelib1.inc\" (no other file is read)", st);
            continue;
        }
        if (name == "qreg" || name == "creg") {
            const bool isq = name == "qreg";
            const auto lb = body.find('[');
            const std::string nm = trim(body.substr(0, lb));
            const int sz = lb == std::string::npos ? -1 : bracketed(body, lb);
            int& total = isq ? C.n : C.nclbits;
            if (nm.empty() || leading_word(nm) != nm || sz < 0) refuse("expected name[size]", st);
            if (sz == 0) refuse("a register has at least one bit,", st);
            if (qregs.count(nm) || cregs.count(nm)) refuse("second register with the name '" + nm + "'", st);
            if (sz > kMaxBits - total) refuse("more than " + std::to_string(kMaxBits) + (isq ? " qubits" : " classical bits") + " in all,", st);
            (isq ? qregs : cregs)[nm] = {total, sz};
            total += sz;
            continue;
        }
        if (name == "measure") {
            const auto arrow = body.find("->");
            if (arrow == std::string::npos) refuse("expected measure qubit -> bit", st);
            const Bits qs = resolve(trim(body.substr(0, arrow)), qregs), cs = resolve(trim(body.substr(arrow + 2)), cregs);
            if (qs.second != cs.second) refuse("registers of different sizes", st);
            room_for(qs.second);
            for (int k = 0; k < qs.second; ++k) C.gates.push_back({Op::MEASURE, {qs.first + k}, {}, 0, cs.first + k, "measure"});
            continue;
        }
        if (name == "barrier") {
            for (const auto& a : split(body, ',')) (void)resolve(a, qregs);
            room_for(1);
            C.gates.push_back({Op::BARRIER, {}, {}, 0, -1, "barrier"});
            continue;
        }
        if (name == "reset") {
            const Bits qs = resolve(body, qregs);
            room_for(qs.second);
            for (int k = 0; k < qs.second; ++k) C.gates.push_back({Op::RESET, {qs.first + k}, {}, 0, -1, "reset"});
            continue;
        }
        if (name == "if" || name == "gate" || name == "opaque") refuse("'" + name + "' is not supported yet,", st);
        // gate statement: name[(params)] args
        const GateShape* shape = gate_shape(name);
        if (!shape) refuse("unsupported gate '" + name + "'", st);
        std::vector<std::string> given;
        std::string rest = body;
        if (!rest.empty() && rest[0] == '(') {
            int depth = 0; std::size_t e = 0;
            for (; e < rest.size(); ++e) { if (rest[e] == '(') ++depth; else if (rest[e] == ')' && --depth == 0) break; }
            if (e == rest.size()) refuse("missing )", st);
            given = split(rest.substr(1, e - 1), ',');
            rest = trim(rest.substr(e + 1));
        }
        const auto operands = split(rest, ',');
        const auto count = [](int n, const char* what) { return std::to_string(n) + " " + what + (n == 1 ? "" : "s"); };
        if (int(given.size()) != shape->params) refuse(name + " takes " + count(shape->params, "parameter") + ", got " + std::to_string(given.size()), st);
        if (int(operands.size()) != shape->qubits) refuse(name + " takes " + count(shape->qubits, "qubit") + ", got " + std::to_string(operands.size()), st);
        std::vector<double> params;
        for (const auto& p : given) {
            params.push_back(Expr(p, st).parse());
            if (!std::isfinite(params.back())) refuse("parameter '" + shown(p) + "' is not a finite number", st);
        }
        std::vector<Bits> args;
        int width = 0;   // of the whole registers among the operands, which have one size; 0 if there is none
        for (const auto& a : operands) {
            args.push_back(resolve(a, qregs));
            if (a.find('[') != std::string::npos) continue;
            if (width != 0 && args.back().second != width) refuse("registers of different sizes", st);
            width = args.back().second;
        }
        for (int i = 1; i < shape->qubits; ++i) for (int j = 0; j < i; ++j)   // do two operands overlap?
            if (args[i].first < args[j].first + args[j].second && args[j].first < args[i].first + args[i].second) refuse("one qubit twice", st);
        if (name == "id" || name == "i") continue;   // no gate
        width = std::max(width, 1);
        room_for(width);
        for (int w = 0; w < width; ++w) {
            auto A = [&](int i) { return args[i].first + (args[i].second == 1 ? 0 : w); };
            auto P = [&](int i) { return params[i]; };
            using namespace gates;
            if (name == "x") C.u(A(0), X(), "x");
            else if (name == "y") C.u(A(0), Y(), "y");
            else if (name == "z") C.u(A(0), Z(), "z");
            else if (name == "h") C.u(A(0), H(), "h");
            else if (name == "s") C.u(A(0), S(), "s");
            else if (name == "sdg") C.u(A(0), Sdg(), "sdg");
            else if (name == "t") C.u(A(0), T(), "t");
            else if (name == "tdg") C.u(A(0), Tdg(), "tdg");
            else if (name == "sx") C.u(A(0), SX(), "sx");
            else if (name == "sxdg") C.u(A(0), SXdg(), "sxdg");
            else if (name == "rx") C.u(A(0), RX(P(0)), "rx");
            else if (name == "ry") C.u(A(0), RY(P(0)), "ry");
            else if (name == "rz") C.u(A(0), RZ(P(0)), "rz");
            else if (name == "p" || name == "u1") C.u(A(0), gates::P(P(0)), "p");
            else if (name == "u2") C.u(A(0), U3(PI / 2, P(0), P(1)), "u2");
            else if (name == "u3" || name == "u" || name == "U") C.u(A(0), U3(P(0), P(1), P(2)), "u3");
            else if (name == "cx" || name == "CX") C.cx(A(0), A(1));
            else if (name == "cz") C.cz(A(0), A(1));
            else if (name == "swap") C.swap(A(0), A(1));
            else if (name == "cp" || name == "cu1") C.cp(A(0), A(1), P(0));
            else if (name == "ccx") C.gates.push_back({Op::CCX, {A(0), A(1), A(2)}, {}, 0, -1, "ccx"});
            else refuse("unsupported gate '" + name + "'", st);
        }
    }
    if (C.n == 0) throw std::runtime_error("qasm: the program declares no qubits");
    return C;
}
inline Circuit load_qasm(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::string text;
    for (char c; f.get(c);) text += c;
    if (f.bad()) throw std::runtime_error("cannot read " + path);   // a directory, for example
    Circuit c = parse_qasm(text);
    c.name = path;
    return c;
}

// ------------------------------------------------------------------ benchmark circuits
inline Circuit ghz(int n) {
    Circuit C; C.n = n; C.name = "GHZ-" + std::to_string(n);
    C.h(0);
    for (int i = 0; i + 1 < n; ++i) C.cx(i, i + 1);
    C.measure_all();
    return C;
}

inline Circuit qft(int n) {
    Circuit C; C.n = n; C.name = "QFT-" + std::to_string(n);
    // prepare a non-trivial product input so the output is not uniform
    for (int i = 0; i < n; ++i) C.u(i, gates::RY(0.3 + 0.7 * i), "ry");
    for (int j = n - 1; j >= 0; --j) {
        C.h(j);
        for (int k = j - 1; k >= 0; --k) C.cp(k, j, std::ldexp(PI, k - j));   // pi / 2^(j - k)
    }
    for (int i = 0; i < n / 2; ++i) C.swap(i, n - 1 - i);
    C.measure_all();
    return C;
}

// Bernstein–Vazirani: n data qubits + 1 ancilla; ideal output = secret
inline Circuit bernstein_vazirani(int n, unsigned long long secret) {
    Circuit C; C.n = n + 1; C.name = "BV-" + std::to_string(n);
    C.x(n); C.h(n);
    for (int i = 0; i < n; ++i) C.h(i);
    for (int i = 0; i < std::min(n, 64); ++i) if ((secret >> i) & 1ULL) C.cx(i, n);
    for (int i = 0; i < n; ++i) C.h(i);
    for (int i = 0; i < n; ++i) C.measure(i, i);
    return C;
}

// Partition edges into matchings (greedy edge colouring) — used to lay out simultaneous 2q layers.
inline std::vector<std::vector<std::pair<int, int>>> edge_layers(const std::vector<std::pair<int, int>>& edges, int nq) {
    std::vector<std::vector<std::pair<int, int>>> layers;
    std::vector<std::vector<int>> used;   // per layer, per qubit
    for (auto e : edges) {
        if (e.first < 0 || e.first >= nq || e.second < 0 || e.second >= nq || e.first == e.second)
            throw std::runtime_error("edge_layers: edge " + std::to_string(e.first) + "-" + std::to_string(e.second) + " does not join two of " + std::to_string(nq) + " qubits");
        std::size_t L = 0;
        for (; L < layers.size(); ++L) if (!used[L][e.first] && !used[L][e.second]) break;
        if (L == layers.size()) { layers.emplace_back(); used.emplace_back(nq, 0); }
        layers[L].push_back(e); used[L][e.first] = used[L][e.second] = 1;
    }
    return layers;
}

// Random "supremacy-style" circuit on physical couplers: cycles of random {sqrt X, sqrt Y, sqrt W} + CZ layer
inline Circuit random_xeb(int nq, const std::vector<std::pair<int, int>>& edges, int cycles, unsigned seed) {
    Circuit C; C.n = nq; C.name = "XEB-" + std::to_string(cycles);
    std::mt19937 rng(seed);
    const auto layers = edge_layers(edges, nq);
    std::vector<int> last(nq, -1);
    for (int cyc = 0; cyc < cycles; ++cyc) {
        for (int q = 0; q < nq; ++q) {
            int g;
            do { g = int(rng() % 3); } while (g == last[q]);
            last[q] = g;
            C.u(q, g == 0 ? gates::SX() : (g == 1 ? gates::SY() : gates::SW()), g == 0 ? "sx" : (g == 1 ? "sy" : "sw"));
        }
        if (!layers.empty()) for (auto [a, b] : layers[cyc % layers.size()]) C.cz(a, b);
    }
    for (int q = 0; q < nq; ++q) { int g; do { g = int(rng() % 3); } while (g == last[q]); C.u(q, g == 0 ? gates::SX() : (g == 1 ? gates::SY() : gates::SW()), "r"); }
    C.measure_all();
    return C;
}

} // namespace qpuforge
