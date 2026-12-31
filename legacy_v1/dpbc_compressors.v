// =============================================================================
// Synthesizable Gate-Level Verilog-2001 RTL for Dual-Polarity XOR-Free
// Approximate 4-2 Compressors and SAPAA-Configured 8x8 Dadda Multiplier (DPBC-H)
// =============================================================================
`timescale 1ns/1ps

// 1. Negative-Polarity High-Accuracy 4-2 Compressor (DPAC-NH, 28T static CMOS)
module dpac_nh (
    input  wire x1, x2, x3, x4,
    output wire s, c
);
    wire np1, np2, b2;
    assign np1 = ~(x1 | x2);                    // NOR2  (4T)
    assign np2 = ~(x3 | x4);                    // NOR2  (4T)
    assign b2  = ~((x1 & x2) | (x3 & x4));      // AOI22 (8T)
    assign c   = ~(np1 | np2);                  // NOR2  (4T)
    assign s   = ~((np1 & np2) | (c & b2));     // AOI22 (8T)
endmodule

// 2. Glitch-Free Positive-Polarity High-Accuracy 4-2 Compressor (DPAC-PH, 34T)
module dpac_ph (
    input  wire x1, x2, x3, x4,
    output wire s, c
);
    wire np1, np2, b2, m;
    assign np1 = ~(x1 | x2);                    // NOR2  (4T)
    assign np2 = ~(x3 | x4);                    // NOR2  (4T)
    assign b2  = ~((x1 & x2) | (x3 & x4));      // AOI22 (8T)
    assign m   = ~(np1 | np2);                  // NOR2  (4T) - decoupled node
    assign c   = ~((np1 | np2) & b2);           // OAI21 (6T) - positive carry
    assign s   = ~((np1 & np2) | (m & b2));     // AOI22 (8T) - glitch-free sum
endmodule

// 3. Ultra-Compact Positive-Polarity Low-Weight Compressor (DPAC-PL, 16T)
module dpac_pl (
    input  wire x1, x2, x3, x4,
    output wire s, c
);
    wire np1, np2;
    assign np1 = ~(x1 | x2);                    // NOR2  (4T)
    assign np2 = ~(x3 | x4);                    // NOR2  (4T)
    assign s   = ~(np1 & np2);                  // NAND2 (4T)
    assign c   = ~(np1 | np2);                  // NOR2  (4T)
endmodule

// 4. Ultra-Compact Negative-Polarity Low-Weight Compressor (DPAC-NL, 22T)
module dpac_nl (
    input  wire x1, x2, x3, x4,
    output wire s, c
);
    wire np1, np2, b2;
    assign np1 = ~(x1 | x2);                    // NOR2  (4T)
    assign np2 = ~(x3 | x4);                    // NOR2  (4T)
    assign b2  = ~((x1 & x2) | (x3 & x4));      // AOI22 (8T)
    assign s   = ~(np1 & np2);                  // NAND2 (4T)
    assign c   = ~b2;                           // INV   (2T)
endmodule

// Exact Half Adder, Full Adder, and Exact 4-2 Compressor (for MSB columns 9..14)
module exact_ha (
    input  wire a, b,
    output wire s, c
);
    assign s = a ^ b;
    assign c = a & b;
endmodule

module exact_fa (
    input  wire a, b, cin,
    output wire s, cout
);
    assign s    = a ^ b ^ cin;
    assign cout = (a & b) | (b & cin) | (a & cin);
endmodule

module exact_comp42 (
    input  wire x1, x2, x3, x4, cin,
    output wire s, c, cout
);
    wire s1;
    exact_fa u_fa1 (.a(x1), .b(x2), .cin(x3),  .s(s1), .cout(cout));
    exact_fa u_fa2 (.a(s1), .b(x4), .cin(cin), .s(s),  .cout(c));
endmodule

// =============================================================================
// Top-Level 8x8 SAPAA Dual-Polarity Dadda Multiplier (DPBC-H, k_approx = 8)
// Stage-1 approx slots: C5=NH, C6=NH, C7=(NH,PH), C8=PH
// Stage-2 approx slots: C3=PH, C4=NH, C5=PH, C6=PH, C7=PH, C8=NH
// MSB columns C9..C14 use exact reduction + exact final 13-bit CPA
// =============================================================================
module dpbc_h_mult8x8 (
    input  wire [7:0] a,
    input  wire [7:0] b,
    output wire [15:0] p
);
    // 64 Partial Products: pp[i][j] = a[i] & b[j]
    wire pp [0:7][0:7];
    genvar i, j;
    generate
        for (i = 0; i < 8; i = i + 1) begin : gen_row
            for (j = 0; j < 8; j = j + 1) begin : gen_col
                assign pp[i][j] = a[i] & b[j];
            end
        end
    endgenerate

    // Stage-1 signals
    wire s1_c4_s, s1_c4_c;
    wire s1_c5_s, s1_c5_c;
    wire s1_c6_s0, s1_c6_c0, s1_c6_s1, s1_c6_c1;
    wire s1_c7_s0, s1_c7_c0, s1_c7_s1, s1_c7_c1;
    wire s1_c8_s0, s1_c8_c0, s1_c8_s1, s1_c8_c1;
    wire s1_c9_s0, s1_c9_c0, s1_c9_co, s1_c9_s1, s1_c9_c1;
    wire s1_c10_s0, s1_c10_c0, s1_c10_co;
    wire s1_c11_s, s1_c11_c;

    // Col 4: 1 HA
    exact_ha u_s1_c4 (.a(pp[0][4]), .b(pp[1][3]), .s(s1_c4_s), .c(s1_c4_c));
    // Col 5: 1 DPAC-NH
    dpac_nh  u_s1_c5 (.x1(pp[0][5]), .x2(pp[1][4]), .x3(pp[2][3]), .x4(pp[3][2]), .s(s1_c5_s), .c(s1_c5_c));
    // Col 6: 1 DPAC-NH + 1 HA
    dpac_nh  u_s1_c6a(.x1(pp[0][6]), .x2(pp[1][5]), .x3(pp[2][4]), .x4(pp[3][3]), .s(s1_c6_s0), .c(s1_c6_c0));
    exact_ha u_s1_c6b(.a(pp[4][2]), .b(pp[5][1]), .s(s1_c6_s1), .c(s1_c6_c1));
    // Col 7: 1 DPAC-NH + 1 DPAC-PH (same-column bias cancellation)
    dpac_nh  u_s1_c7a(.x1(pp[0][7]), .x2(pp[1][6]), .x3(pp[2][5]), .x4(pp[3][4]), .s(s1_c7_s0), .c(s1_c7_c0));
    dpac_ph  u_s1_c7b(.x1(pp[4][3]), .x2(pp[5][2]), .x3(pp[6][1]), .x4(pp[7][0]), .s(s1_c7_s1), .c(s1_c7_c1));
    // Col 8: 1 DPAC-PH + 1 FA
    dpac_ph  u_s1_c8a(.x1(pp[1][7]), .x2(pp[2][6]), .x3(pp[3][5]), .x4(pp[4][4]), .s(s1_c8_s0), .c(s1_c8_c0));
    exact_fa u_s1_c8b(.a(pp[5][3]), .b(pp[6][2]), .cin(pp[7][1]), .s(s1_c8_s1), .cout(s1_c8_c1));
    // Col 9 (Exact): 1 Exact 4-2 + 1 HA
    exact_comp42 u_s1_c9a(.x1(pp[2][7]), .x2(pp[3][6]), .x3(pp[4][5]), .x4(pp[5][4]), .cin(1'b0), .s(s1_c9_s0), .c(s1_c9_c0), .cout(s1_c9_co));
    exact_ha     u_s1_c9b(.a(pp[6][3]), .b(pp[7][2]), .s(s1_c9_s1), .c(s1_c9_c1));
    // Col 10 (Exact): 1 Exact 4-2 (receives horizontal cout from Col 9)
    exact_comp42 u_s1_c10(.x1(pp[3][7]), .x2(pp[4][6]), .x3(pp[5][5]), .x4(pp[6][4]), .cin(s1_c9_co), .s(s1_c10_s0), .c(s1_c10_c0), .cout(s1_c10_co));
    // Col 11 (Exact): 1 HA (note s1_c10_co enters Col 11 Stage 2 via exact FA/4-2)
    exact_ha     u_s1_c11(.a(pp[4][7]), .b(pp[5][6]), .s(s1_c11_s), .c(s1_c11_c));

    // Stage-2 signals
    wire s2_c2_s, s2_c2_c;
    wire s2_c3_s, s2_c3_c;
    wire s2_c4_s, s2_c4_c;
    wire s2_c5_s, s2_c5_c;
    wire s2_c6_s, s2_c6_c;
    wire s2_c7_s, s2_c7_c;
    wire s2_c8_s, s2_c8_c;
    wire s2_c9_s, s2_c9_c, s2_c9_co;
    wire s2_c10_s, s2_c10_c, s2_c10_co;
    wire s2_c11_s, s2_c11_c, s2_c11_co;
    wire s2_c12_s, s2_c12_c, s2_c12_co;
    wire s2_c13_s, s2_c13_c;

    // Col 2: 1 FA
    exact_fa u_s2_c2 (.a(pp[0][2]), .b(pp[1][1]), .cin(pp[2][0]), .s(s2_c2_s), .cout(s2_c2_c));
    // Col 3..8: SAPAA Stage-2 Approximate 4-2 Compressors
    dpac_ph  u_s2_c3 (.x1(pp[0][3]), .x2(pp[1][2]), .x3(pp[2][1]), .x4(pp[3][0]), .s(s2_c3_s), .c(s2_c3_c));
    dpac_nh  u_s2_c4 (.x1(s1_c4_s),  .x2(pp[2][2]), .x3(pp[3][1]), .x4(pp[4][0]), .s(s2_c4_s), .c(s2_c4_c));
    dpac_ph  u_s2_c5 (.x1(s1_c4_c),  .x2(s1_c5_s),  .x3(pp[4][1]), .x4(pp[5][0]), .s(s2_c5_s), .c(s2_c5_c));
    dpac_ph  u_s2_c6 (.x1(s1_c5_c),  .x2(s1_c6_s0), .x3(s1_c6_s1), .x4(pp[6][0]), .s(s2_c6_s), .c(s2_c6_c));
    dpac_ph  u_s2_c7 (.x1(s1_c6_c0), .x2(s1_c6_c1), .x3(s1_c7_s0), .x4(s1_c7_s1), .s(s2_c7_s), .c(s2_c7_c));
    dpac_nh  u_s2_c8 (.x1(s1_c7_c0), .x2(s1_c7_c1), .x3(s1_c8_s0), .x4(s1_c8_s1), .s(s2_c8_s), .c(s2_c8_c));

    // Col 9..13: Exact Stage-2 Reduction
    exact_comp42 u_s2_c9 (.x1(s1_c8_c0), .x2(s1_c8_c1), .x3(s1_c9_s0),  .x4(s1_c9_s1), .cin(1'b0),      .s(s2_c9_s),  .c(s2_c9_c),  .cout(s2_c9_co));
    exact_comp42 u_s2_c10(.x1(s1_c9_c0), .x2(s1_c9_c1), .x3(s1_c10_s0), .x4(pp[7][3]), .cin(s2_c9_co),  .s(s2_c10_s), .c(s2_c10_c), .cout(s2_c10_co));
    exact_comp42 u_s2_c11(.x1(s1_c10_c0),.x2(s1_c11_s), .x3(pp[6][5]),  .x4(pp[7][4]), .cin(s2_c10_co), .s(s2_c11_s), .c(s2_c11_c), .cout(s2_c11_co));
    exact_comp42 u_s2_c12(.x1(s1_c11_c), .x2(pp[5][7]), .x3(pp[6][6]),  .x4(pp[7][5]), .cin(s2_c11_co), .s(s2_c12_s), .c(s2_c12_c), .cout(s2_c12_co));
    exact_fa     u_s2_c13(.a(pp[6][7]),  .b(pp[7][6]),  .cin(s2_c12_co),.s(s2_c13_s),  .cout(s2_c13_c));

    // Final Exact Carry-Propagate Addition (including s1_c10_co at weight 2^11)
    wire [15:0] row_a = {1'b0, pp[7][7], s2_c13_s, s2_c12_s, s2_c11_s, s2_c10_s, s2_c9_s,
                         s2_c8_s, s2_c7_s, s2_c6_s, s2_c5_s, s2_c4_s, s2_c3_s, s2_c2_s, pp[0][1], pp[0][0]};
    wire [15:0] row_b = {1'b0, s2_c13_c, s2_c12_c, s2_c11_c, s2_c10_c, s2_c9_c, s2_c8_c,
                         s2_c7_c, s2_c6_c, s2_c5_c, s2_c4_c, s2_c3_c, s2_c2_c, 1'b0, pp[1][0], 1'b0};
    wire [15:0] row_c = {4'b0000, s1_c10_co, 11'b0};
    assign p = row_a + row_b + row_c;
endmodule
