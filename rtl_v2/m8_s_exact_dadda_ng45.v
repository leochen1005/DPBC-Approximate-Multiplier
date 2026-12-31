`timescale 1ns/1ps
// Structural Nangate 45nm Gate-Level Library of Exact, Baseline & Proposed 4-2 Compressors

module exact_ha (input wire a, b, output wire s, c);
    HA_X1 u_ha (.A(a), .B(b), .CO(c), .S(s));
endmodule

module exact_fa (input wire a, b, cin, output wire s, cout);
    FA_X1 u_fa (.A(a), .B(b), .CI(cin), .CO(cout), .S(s));
endmodule

module exact_comp42 (input wire x1, x2, x3, x4, cin, output wire s, c, cout);
    wire s1;
    FA_X1 u_fa1 (.A(x1), .B(x2), .CI(x3),  .CO(cout), .S(s1));
    FA_X1 u_fa2 (.A(s1), .B(x4), .CI(cin), .CO(c),    .S(s));
endmodule

// Momeni et al., IEEE Trans. Comput. 2015 (Design 2)
module momeni_d2 (input wire x1, x2, x3, x4, output wire s, c);
    wire nx12, nx34, o12, o34;
    XNOR2_X1 g0 (.A(x1), .B(x2), .ZN(nx12));
    XNOR2_X1 g1 (.A(x3), .B(x4), .ZN(nx34));
    OR2_X1   g2 (.A1(nx12), .A2(nx34), .ZN(s));
    OR2_X1   g3 (.A1(x1), .A2(x2), .ZN(o12));
    OR2_X1   g4 (.A1(x3), .A2(x4), .ZN(o34));
    AND2_X1  g5 (.A1(o12), .A2(o34), .ZN(c));
endmodule

// Yang et al., IEEE DFTS 2015 / Strollo et al., IEEE TCAS-I 2020 (Yang1)
module yang1 (input wire x1, x2, x3, x4, output wire s, c);
    wire p1, p2, px, g1, g2, g12, t1, t2;
    XOR2_X1 g0 (.A(x1), .B(x2), .Z(p1));
    XOR2_X1 g_1 (.A(x3), .B(x4), .Z(p2));
    XOR2_X1 g_2 (.A(p1), .B(p2), .Z(px));
    AND2_X1 g_3 (.A1(x1), .A2(x2), .ZN(g1));
    AND2_X1 g_4 (.A1(x3), .A2(x4), .ZN(g2));
    AND2_X1 g_5 (.A1(g1), .A2(g2), .ZN(g12));
    OR2_X1  g_6 (.A1(px), .A2(g12), .ZN(s));
    OR2_X1  g_7 (.A1(g1), .A2(g2), .ZN(t1));
    AND2_X1 g_8 (.A1(p1), .A2(p2), .ZN(t2));
    OR2_X1  g_9 (.A1(t1), .A2(t2), .ZN(c));
endmodule

// Venkatachalam & Ko, IEEE TVLSI 2017 (VK17)
module vk17 (input wire x1, x2, x3, x4, output wire s, c);
    wire w1, w2, p1, p2, w12;
    AND2_X1 g0 (.A1(x1), .A2(x2), .ZN(w1));
    AND2_X1 g1 (.A1(x3), .A2(x4), .ZN(w2));
    XOR2_X1 g2 (.A(x1), .B(x2), .Z(p1));
    XOR2_X1 g3 (.A(x3), .B(x4), .Z(p2));
    AND2_X1 g4 (.A1(w1), .A2(w2), .ZN(w12));
    OR3_X1  g5 (.A1(p1), .A2(p2), .A3(w12), .ZN(s));
    OR2_X1  g6 (.A1(w1), .A2(w2), .ZN(c));
endmodule

// Esposito et al., IEEE TCAS-I 2018 (4-gate XOR-free positive-bias)
module esposito_4g (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    NAND2_X1 g2 (.A1(np1), .A2(np2), .ZN(s));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(c));
endmodule

// Sabetzadeh et al., IEEE TCAS-I 2019 (Majority-based)
module sabetzadeh19 (input wire x1, x2, x3, x4, output wire s, c);
    wire t1, t2;
    LOGIC1_X1 g_s (.Z(s));
    OR2_X1  g0 (.A1(x1), .A2(x3), .ZN(t1));
    AND2_X1 g1 (.A1(x1), .A2(x3), .ZN(t2));
    // c = (x4 & t1) | t2 = ~(~t2 & ~(x4 & t1))
    wire nt2, noa;
    INV_X1   g2 (.A(t2), .ZN(nt2));
    NAND2_X1 g3 (.A1(x4), .A2(t1), .ZN(noa));
    NAND2_X1 g4 (.A1(nt2), .A2(noa), .ZN(c));
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Negative Compressor NC, minimal 3-gate Nangate45 = 3.458 um^2)
module park_nc (input wire x1, x2, x3, x4, output wire s, c);
    wire b2;
    OR4_X1   g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(s));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    INV_X1   g2 (.A(b2), .ZN(c));
endmodule

// Park, Kung & Lee, IEEE TCAS-I 2021 (Positive Compressor PC)
module park_pc (input wire x1, x2, x3, x4, output wire s, c);
    wire g12, o34, g34, no1;
    OR4_X1   g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(s));
    AND2_X1  g1 (.A1(x1), .A2(x2), .ZN(g12));
    OR2_X1   g2 (.A1(x3), .A2(x4), .ZN(o34));
    AND2_X1  g3 (.A1(x3), .A2(x4), .ZN(g34));
    AOI21_X1 g4 (.A(g12), .B1(x2), .B2(o34), .ZN(no1));
    wire ng34;
    INV_X1   g5 (.A(g34), .ZN(ng34));
    NAND2_X1 g6 (.A1(no1), .A2(ng34), .ZN(c));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound37/solution2.v)
module minac37 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5;
    NOR2_X1  g0 (.A1(x2), .A2(x3), .ZN(n4));
    NOR2_X1  g1 (.A1(x1), .A2(x4), .ZN(n5));
    NOR2_X1  g2 (.A1(n4), .A2(n5), .ZN(c));
    AOI21_X1 g3 (.A(c), .B1(n4), .B2(n5), .ZN(s));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound10/solution2.v — has n5->c->s glitch!)
module minac10 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5, n6;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(n4));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(n5));
    OAI21_X1 g2 (.A(n5), .B1(x3), .B2(x4), .ZN(n6));
    OAI21_X1 g3 (.A(n5), .B1(n4), .B2(n6), .ZN(c));
    AOI22_X1 g4 (.A1(n4), .A2(n6), .B1(n5), .B2(c), .ZN(s));
endmodule

// Wang & Qian, IEEE ISCAS 2022 (Official SJTU MinAC medBound1/solution1.v)
module minac1 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4, n5, n6;
    NOR4_X1  g0 (.A1(x1), .A2(x2), .A3(x3), .A4(x4), .ZN(n4));
    OAI22_X1 g1 (.A1(x1), .A2(x4), .B1(x2), .B2(x3), .ZN(n5));
    AOI22_X1 g2 (.A1(x1), .A2(x4), .B1(x2), .B2(x3), .ZN(n6));
    NAND2_X1 g3 (.A1(n5), .A2(n6), .ZN(c));
    OAI22_X1 g4 (.A1(n4), .A2(c), .B1(n5), .B2(n6), .ZN(s));
endmodule

// Sadeghi et al., IEEE TCAS-II Dec. 2024 (8T ACMLC)
module sadeghi24 (input wire x1, x2, x3, x4, output wire s, c);
    wire n13, nx2;
    LOGIC1_X1 g_s (.Z(s));
    NAND2_X1 g0 (.A1(x1), .A2(x3), .ZN(n13));
    INV_X1   g1 (.A(x2), .ZN(nx2));
    NAND2_X1 g2 (.A1(n13), .A2(nx2), .ZN(c));
endmodule

// Proposed DPAC-NH: XOR-Free Pair-Symmetric Negative-Polarity (28T, 5 gates, 5.054 um^2)
module dpac_nh (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(c));
    AOI22_X1 g4 (.A1(np1), .A2(np2), .B1(c), .B2(b2), .ZN(s));
endmodule

// Naive 30T DPAC-PH (ablation: coupled b2->c->s reconvergent glitch!)
module dpac_ph_30t (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g3 (.A(b2), .B1(np1), .B2(np2), .ZN(c));
    AOI22_X1 g4 (.A1(np1), .A2(np2), .B1(c), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-PH: Glitch-Free Carry-Sum Decoupled Positive-Polarity (34T, 6 gates, 6.118 um^2)
module dpac_ph (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    NOR2_X1  g3 (.A1(np1), .A2(np2), .ZN(m));
    OAI21_X1 g4 (.A(b2), .B1(np1), .B2(np2), .ZN(c));
    AOI22_X1 g5 (.A1(np1), .A2(np2), .B1(m), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-PA: Glitch-Free Carry-Sum Decoupled Asymmetric Positive (36T, 6 gates, 6.384 um^2)
// Errors: 1100 (+1), 1111 (-1); decouples C->S to eliminate MinAC-10 static-1 glitch!
module dpac_pa (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, b2, n6, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    AOI22_X1 g1 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g2 (.A(b2), .B1(x3), .B2(x4), .ZN(n6));
    NOR2_X1  g3 (.A1(np1), .A2(n6), .ZN(m));
    OAI21_X1 g4 (.A(b2), .B1(np1), .B2(n6), .ZN(c));
    AOI22_X1 g5 (.A1(np1), .A2(n6), .B1(m), .B2(b2), .ZN(s));
endmodule

// Proposed DPAC-NA: Glitch-Free Asymmetric Negative Mirror (40T, 7 gates, 7.182 um^2)
// Errors: 1100 (-1), 1111 (-1); zero C->S dependency!
module dpac_na (input wire x1, x2, x3, x4, output wire s, c);
    wire np1, np2, b2, n6, m;
    NOR2_X1  g0 (.A1(x1), .A2(x2), .ZN(np1));
    NOR2_X1  g1 (.A1(x3), .A2(x4), .ZN(np2));
    AOI22_X1 g2 (.A1(x1), .A2(x2), .B1(x3), .B2(x4), .ZN(b2));
    OAI21_X1 g3 (.A(b2), .B1(x3), .B2(x4), .ZN(n6));
    NOR2_X1  g4 (.A1(np1), .A2(np2), .ZN(m));
    AOI21_X1 g5 (.A(np2), .B1(np1), .B2(b2), .ZN(c));
    AOI22_X1 g6 (.A1(np1), .A2(n6), .B1(m), .B2(b2), .ZN(s));
endmodule

module m8_s_exact_dadda (
    input  wire [7:0]  a,
    input  wire [7:0]  b,
    output wire [15:0] p
);
    wire pp_0_0; AND2_X1 u_pp_0_0 (.A1(a[0]), .A2(b[0]), .ZN(pp_0_0));
    wire pp_0_1; AND2_X1 u_pp_0_1 (.A1(a[0]), .A2(b[1]), .ZN(pp_0_1));
    wire pp_0_2; AND2_X1 u_pp_0_2 (.A1(a[0]), .A2(b[2]), .ZN(pp_0_2));
    wire pp_0_3; AND2_X1 u_pp_0_3 (.A1(a[0]), .A2(b[3]), .ZN(pp_0_3));
    wire pp_0_4; AND2_X1 u_pp_0_4 (.A1(a[0]), .A2(b[4]), .ZN(pp_0_4));
    wire pp_0_5; AND2_X1 u_pp_0_5 (.A1(a[0]), .A2(b[5]), .ZN(pp_0_5));
    wire pp_0_6; AND2_X1 u_pp_0_6 (.A1(a[0]), .A2(b[6]), .ZN(pp_0_6));
    wire pp_0_7; NAND2_X1 u_pp_0_7 (.A1(a[0]), .A2(b[7]), .ZN(pp_0_7));
    wire pp_1_0; AND2_X1 u_pp_1_0 (.A1(a[1]), .A2(b[0]), .ZN(pp_1_0));
    wire pp_1_1; AND2_X1 u_pp_1_1 (.A1(a[1]), .A2(b[1]), .ZN(pp_1_1));
    wire pp_1_2; AND2_X1 u_pp_1_2 (.A1(a[1]), .A2(b[2]), .ZN(pp_1_2));
    wire pp_1_3; AND2_X1 u_pp_1_3 (.A1(a[1]), .A2(b[3]), .ZN(pp_1_3));
    wire pp_1_4; AND2_X1 u_pp_1_4 (.A1(a[1]), .A2(b[4]), .ZN(pp_1_4));
    wire pp_1_5; AND2_X1 u_pp_1_5 (.A1(a[1]), .A2(b[5]), .ZN(pp_1_5));
    wire pp_1_6; AND2_X1 u_pp_1_6 (.A1(a[1]), .A2(b[6]), .ZN(pp_1_6));
    wire pp_1_7; NAND2_X1 u_pp_1_7 (.A1(a[1]), .A2(b[7]), .ZN(pp_1_7));
    wire pp_2_0; AND2_X1 u_pp_2_0 (.A1(a[2]), .A2(b[0]), .ZN(pp_2_0));
    wire pp_2_1; AND2_X1 u_pp_2_1 (.A1(a[2]), .A2(b[1]), .ZN(pp_2_1));
    wire pp_2_2; AND2_X1 u_pp_2_2 (.A1(a[2]), .A2(b[2]), .ZN(pp_2_2));
    wire pp_2_3; AND2_X1 u_pp_2_3 (.A1(a[2]), .A2(b[3]), .ZN(pp_2_3));
    wire pp_2_4; AND2_X1 u_pp_2_4 (.A1(a[2]), .A2(b[4]), .ZN(pp_2_4));
    wire pp_2_5; AND2_X1 u_pp_2_5 (.A1(a[2]), .A2(b[5]), .ZN(pp_2_5));
    wire pp_2_6; AND2_X1 u_pp_2_6 (.A1(a[2]), .A2(b[6]), .ZN(pp_2_6));
    wire pp_2_7; NAND2_X1 u_pp_2_7 (.A1(a[2]), .A2(b[7]), .ZN(pp_2_7));
    wire pp_3_0; AND2_X1 u_pp_3_0 (.A1(a[3]), .A2(b[0]), .ZN(pp_3_0));
    wire pp_3_1; AND2_X1 u_pp_3_1 (.A1(a[3]), .A2(b[1]), .ZN(pp_3_1));
    wire pp_3_2; AND2_X1 u_pp_3_2 (.A1(a[3]), .A2(b[2]), .ZN(pp_3_2));
    wire pp_3_3; AND2_X1 u_pp_3_3 (.A1(a[3]), .A2(b[3]), .ZN(pp_3_3));
    wire pp_3_4; AND2_X1 u_pp_3_4 (.A1(a[3]), .A2(b[4]), .ZN(pp_3_4));
    wire pp_3_5; AND2_X1 u_pp_3_5 (.A1(a[3]), .A2(b[5]), .ZN(pp_3_5));
    wire pp_3_6; AND2_X1 u_pp_3_6 (.A1(a[3]), .A2(b[6]), .ZN(pp_3_6));
    wire pp_3_7; NAND2_X1 u_pp_3_7 (.A1(a[3]), .A2(b[7]), .ZN(pp_3_7));
    wire pp_4_0; AND2_X1 u_pp_4_0 (.A1(a[4]), .A2(b[0]), .ZN(pp_4_0));
    wire pp_4_1; AND2_X1 u_pp_4_1 (.A1(a[4]), .A2(b[1]), .ZN(pp_4_1));
    wire pp_4_2; AND2_X1 u_pp_4_2 (.A1(a[4]), .A2(b[2]), .ZN(pp_4_2));
    wire pp_4_3; AND2_X1 u_pp_4_3 (.A1(a[4]), .A2(b[3]), .ZN(pp_4_3));
    wire pp_4_4; AND2_X1 u_pp_4_4 (.A1(a[4]), .A2(b[4]), .ZN(pp_4_4));
    wire pp_4_5; AND2_X1 u_pp_4_5 (.A1(a[4]), .A2(b[5]), .ZN(pp_4_5));
    wire pp_4_6; AND2_X1 u_pp_4_6 (.A1(a[4]), .A2(b[6]), .ZN(pp_4_6));
    wire pp_4_7; NAND2_X1 u_pp_4_7 (.A1(a[4]), .A2(b[7]), .ZN(pp_4_7));
    wire pp_5_0; AND2_X1 u_pp_5_0 (.A1(a[5]), .A2(b[0]), .ZN(pp_5_0));
    wire pp_5_1; AND2_X1 u_pp_5_1 (.A1(a[5]), .A2(b[1]), .ZN(pp_5_1));
    wire pp_5_2; AND2_X1 u_pp_5_2 (.A1(a[5]), .A2(b[2]), .ZN(pp_5_2));
    wire pp_5_3; AND2_X1 u_pp_5_3 (.A1(a[5]), .A2(b[3]), .ZN(pp_5_3));
    wire pp_5_4; AND2_X1 u_pp_5_4 (.A1(a[5]), .A2(b[4]), .ZN(pp_5_4));
    wire pp_5_5; AND2_X1 u_pp_5_5 (.A1(a[5]), .A2(b[5]), .ZN(pp_5_5));
    wire pp_5_6; AND2_X1 u_pp_5_6 (.A1(a[5]), .A2(b[6]), .ZN(pp_5_6));
    wire pp_5_7; NAND2_X1 u_pp_5_7 (.A1(a[5]), .A2(b[7]), .ZN(pp_5_7));
    wire pp_6_0; AND2_X1 u_pp_6_0 (.A1(a[6]), .A2(b[0]), .ZN(pp_6_0));
    wire pp_6_1; AND2_X1 u_pp_6_1 (.A1(a[6]), .A2(b[1]), .ZN(pp_6_1));
    wire pp_6_2; AND2_X1 u_pp_6_2 (.A1(a[6]), .A2(b[2]), .ZN(pp_6_2));
    wire pp_6_3; AND2_X1 u_pp_6_3 (.A1(a[6]), .A2(b[3]), .ZN(pp_6_3));
    wire pp_6_4; AND2_X1 u_pp_6_4 (.A1(a[6]), .A2(b[4]), .ZN(pp_6_4));
    wire pp_6_5; AND2_X1 u_pp_6_5 (.A1(a[6]), .A2(b[5]), .ZN(pp_6_5));
    wire pp_6_6; AND2_X1 u_pp_6_6 (.A1(a[6]), .A2(b[6]), .ZN(pp_6_6));
    wire pp_6_7; NAND2_X1 u_pp_6_7 (.A1(a[6]), .A2(b[7]), .ZN(pp_6_7));
    wire pp_7_0; NAND2_X1 u_pp_7_0 (.A1(a[7]), .A2(b[0]), .ZN(pp_7_0));
    wire pp_7_1; NAND2_X1 u_pp_7_1 (.A1(a[7]), .A2(b[1]), .ZN(pp_7_1));
    wire pp_7_2; NAND2_X1 u_pp_7_2 (.A1(a[7]), .A2(b[2]), .ZN(pp_7_2));
    wire pp_7_3; NAND2_X1 u_pp_7_3 (.A1(a[7]), .A2(b[3]), .ZN(pp_7_3));
    wire pp_7_4; NAND2_X1 u_pp_7_4 (.A1(a[7]), .A2(b[4]), .ZN(pp_7_4));
    wire pp_7_5; NAND2_X1 u_pp_7_5 (.A1(a[7]), .A2(b[5]), .ZN(pp_7_5));
    wire pp_7_6; NAND2_X1 u_pp_7_6 (.A1(a[7]), .A2(b[6]), .ZN(pp_7_6));
    wire pp_7_7; AND2_X1 u_pp_7_7 (.A1(a[7]), .A2(b[7]), .ZN(pp_7_7));
    wire s1_c4_s, s1_c4_c;
    exact_ha u_s1_c4 (.a(pp_0_4), .b(pp_1_3), .s(s1_c4_s), .c(s1_c4_c));
    wire S1_C5_0_s, S1_C5_0_c, S1_C5_0_co;
    exact_comp42 u_S1_C5_0 (.x1(pp_0_5), .x2(pp_1_4), .x3(pp_2_3), .x4(pp_3_2), .cin(1'b0), .s(S1_C5_0_s), .c(S1_C5_0_c), .cout(S1_C5_0_co));
    wire S1_C6_0_s, S1_C6_0_c, S1_C6_0_co;
    exact_comp42 u_S1_C6_0 (.x1(pp_0_6), .x2(pp_1_5), .x3(pp_2_4), .x4(pp_3_3), .cin(S1_C5_0_co), .s(S1_C6_0_s), .c(S1_C6_0_c), .cout(S1_C6_0_co));
    wire s1_c6_ha_s, s1_c6_ha_c;
    exact_ha u_s1_c6_ha (.a(pp_4_2), .b(pp_5_1), .s(s1_c6_ha_s), .c(s1_c6_ha_c));
    wire S1_C7_0_s, S1_C7_0_c, S1_C7_0_co;
    exact_comp42 u_S1_C7_0 (.x1(pp_0_7), .x2(pp_1_6), .x3(pp_2_5), .x4(pp_3_4), .cin(S1_C6_0_co), .s(S1_C7_0_s), .c(S1_C7_0_c), .cout(S1_C7_0_co));
    wire S1_C7_1_s, S1_C7_1_c, S1_C7_1_co;
    exact_comp42 u_S1_C7_1 (.x1(pp_4_3), .x2(pp_5_2), .x3(pp_6_1), .x4(pp_7_0), .cin(1'b0), .s(S1_C7_1_s), .c(S1_C7_1_c), .cout(S1_C7_1_co));
    wire S1_C8_0_s, S1_C8_0_c, S1_C8_0_co;
    exact_comp42 u_S1_C8_0 (.x1(pp_1_7), .x2(pp_2_6), .x3(pp_3_5), .x4(pp_4_4), .cin(S1_C7_0_co), .s(S1_C8_0_s), .c(S1_C8_0_c), .cout(S1_C8_0_co));
    wire s1_c8_ex_s, s1_c8_ex_c, s1_c8_ex_co;
    exact_comp42 u_s1_c8_ex (.x1(pp_5_3), .x2(pp_6_2), .x3(pp_7_1), .x4(S1_C7_1_co), .cin(1'b1), .s(s1_c8_ex_s), .c(s1_c8_ex_c), .cout(s1_c8_ex_co));
    wire S1_C9_0_s, S1_C9_0_c, S1_C9_0_co;
    exact_comp42 u_S1_C9_0 (.x1(pp_2_7), .x2(pp_3_6), .x3(pp_4_5), .x4(pp_5_4), .cin(s1_c8_ex_co), .s(S1_C9_0_s), .c(S1_C9_0_c), .cout(S1_C9_0_co));
    wire s1_c9_fa_s, s1_c9_fa_c;
    exact_fa u_s1_c9_fa (.a(pp_6_3), .b(pp_7_2), .cin(S1_C8_0_co), .s(s1_c9_fa_s), .cout(s1_c9_fa_c));
    wire S1_C10_0_s, S1_C10_0_c, S1_C10_0_co;
    exact_comp42 u_S1_C10_0 (.x1(pp_3_7), .x2(pp_4_6), .x3(pp_5_5), .x4(pp_6_4), .cin(S1_C9_0_co), .s(S1_C10_0_s), .c(S1_C10_0_c), .cout(S1_C10_0_co));
    wire s1_c11_fa_s, s1_c11_fa_c;
    exact_fa u_s1_c11_fa (.a(pp_4_7), .b(pp_5_6), .cin(pp_6_5), .s(s1_c11_fa_s), .cout(s1_c11_fa_c));
    wire s2_c2_s, s2_c2_c;
    exact_fa u_s2_c2 (.a(pp_0_2), .b(pp_1_1), .cin(pp_2_0), .s(s2_c2_s), .cout(s2_c2_c));
    wire S2_C3_s, S2_C3_c, S2_C3_co;
    exact_comp42 u_S2_C3 (.x1(pp_0_3), .x2(pp_1_2), .x3(pp_2_1), .x4(pp_3_0), .cin(1'b0), .s(S2_C3_s), .c(S2_C3_c), .cout(S2_C3_co));
    wire S2_C4_s, S2_C4_c, S2_C4_co;
    exact_comp42 u_S2_C4 (.x1(s1_c4_s), .x2(pp_2_2), .x3(pp_3_1), .x4(pp_4_0), .cin(S2_C3_co), .s(S2_C4_s), .c(S2_C4_c), .cout(S2_C4_co));
    wire S2_C5_s, S2_C5_c, S2_C5_co;
    exact_comp42 u_S2_C5 (.x1(s1_c4_c), .x2(S1_C5_0_s), .x3(pp_4_1), .x4(pp_5_0), .cin(S2_C4_co), .s(S2_C5_s), .c(S2_C5_c), .cout(S2_C5_co));
    wire S2_C6_s, S2_C6_c, S2_C6_co;
    exact_comp42 u_S2_C6 (.x1(S1_C5_0_c), .x2(S1_C6_0_s), .x3(s1_c6_ha_s), .x4(pp_6_0), .cin(S2_C5_co), .s(S2_C6_s), .c(S2_C6_c), .cout(S2_C6_co));
    wire S2_C7_s, S2_C7_c, S2_C7_co;
    exact_comp42 u_S2_C7 (.x1(S1_C6_0_c), .x2(s1_c6_ha_c), .x3(S1_C7_0_s), .x4(S1_C7_1_s), .cin(S2_C6_co), .s(S2_C7_s), .c(S2_C7_c), .cout(S2_C7_co));
    wire S2_C8_s, S2_C8_c, S2_C8_co;
    exact_comp42 u_S2_C8 (.x1(S1_C7_0_c), .x2(S1_C7_1_c), .x3(S1_C8_0_s), .x4(s1_c8_ex_s), .cin(S2_C7_co), .s(S2_C8_s), .c(S2_C8_c), .cout(S2_C8_co));
    wire S2_C9_s, S2_C9_c, S2_C9_co;
    exact_comp42 u_S2_C9 (.x1(S1_C8_0_c), .x2(s1_c8_ex_c), .x3(S1_C9_0_s), .x4(s1_c9_fa_s), .cin(S2_C8_co), .s(S2_C9_s), .c(S2_C9_c), .cout(S2_C9_co));
    wire S2_C10_s, S2_C10_c, S2_C10_co;
    exact_comp42 u_S2_C10 (.x1(S1_C9_0_c), .x2(s1_c9_fa_c), .x3(S1_C10_0_s), .x4(pp_7_3), .cin(S2_C9_co), .s(S2_C10_s), .c(S2_C10_c), .cout(S2_C10_co));
    wire S2_C11_s, S2_C11_c, S2_C11_co;
    exact_comp42 u_S2_C11 (.x1(S1_C10_0_c), .x2(s1_c11_fa_s), .x3(pp_7_4), .x4(S1_C10_0_co), .cin(S2_C10_co), .s(S2_C11_s), .c(S2_C11_c), .cout(S2_C11_co));
    wire S2_C12_s, S2_C12_c, S2_C12_co;
    exact_comp42 u_S2_C12 (.x1(pp_5_7), .x2(pp_6_6), .x3(pp_7_5), .x4(s1_c11_fa_c), .cin(S2_C11_co), .s(S2_C12_s), .c(S2_C12_c), .cout(S2_C12_co));
    wire s2_c13_s, s2_c13_c;
    exact_fa u_s2_c13 (.a(pp_6_7), .b(pp_7_6), .cin(S2_C12_co), .s(s2_c13_s), .cout(s2_c13_c));
    assign p[0] = pp_0_0;
    wire cpa_c1; HA_X1 u_cpa_1 (.A(pp_0_1), .B(pp_1_0), .CO(cpa_c1), .S(p[1]));
    wire cpa_c2; HA_X1 u_cpa_2 (.A(s2_c2_s), .B(cpa_c1), .CO(cpa_c2), .S(p[2]));
    wire cpa_c3; FA_X1 u_cpa_3 (.A(S2_C3_s), .B(s2_c2_c), .CI(cpa_c2), .CO(cpa_c3), .S(p[3]));
    wire cpa_c4; FA_X1 u_cpa_4 (.A(S2_C4_s), .B(S2_C3_c), .CI(cpa_c3), .CO(cpa_c4), .S(p[4]));
    wire cpa_c5; FA_X1 u_cpa_5 (.A(S2_C5_s), .B(S2_C4_c), .CI(cpa_c4), .CO(cpa_c5), .S(p[5]));
    wire cpa_c6; FA_X1 u_cpa_6 (.A(S2_C6_s), .B(S2_C5_c), .CI(cpa_c5), .CO(cpa_c6), .S(p[6]));
    wire cpa_c7; FA_X1 u_cpa_7 (.A(S2_C7_s), .B(S2_C6_c), .CI(cpa_c6), .CO(cpa_c7), .S(p[7]));
    wire cpa_c8; FA_X1 u_cpa_8 (.A(S2_C8_s), .B(S2_C7_c), .CI(cpa_c7), .CO(cpa_c8), .S(p[8]));
    wire cpa_c9; FA_X1 u_cpa_9 (.A(S2_C9_s), .B(S2_C8_c), .CI(cpa_c8), .CO(cpa_c9), .S(p[9]));
    wire cpa_c10; FA_X1 u_cpa_10 (.A(S2_C10_s), .B(S2_C9_c), .CI(cpa_c9), .CO(cpa_c10), .S(p[10]));
    wire cpa_c11; FA_X1 u_cpa_11 (.A(S2_C11_s), .B(S2_C10_c), .CI(cpa_c10), .CO(cpa_c11), .S(p[11]));
    wire cpa_c12; FA_X1 u_cpa_12 (.A(S2_C12_s), .B(S2_C11_c), .CI(cpa_c11), .CO(cpa_c12), .S(p[12]));
    wire cpa_c13; FA_X1 u_cpa_13 (.A(s2_c13_s), .B(S2_C12_c), .CI(cpa_c12), .CO(cpa_c13), .S(p[13]));
    wire cpa_c14; FA_X1 u_cpa_14 (.A(pp_7_7), .B(s2_c13_c), .CI(cpa_c13), .CO(cpa_c14), .S(p[14]));
    INV_X1 u_sgn_inv (.A(cpa_c14), .ZN(p[15]));
endmodule