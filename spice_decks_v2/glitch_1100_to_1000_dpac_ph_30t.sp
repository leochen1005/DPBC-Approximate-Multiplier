* Glitch Test dpac_ph_30t 1100_to_1000
.include "F:/SCI_Q2_IC_Paper/eda/pdk/45nm_LP.pm"
.temp 27

.param WN=0.415u
.param WP=0.630u
.param LL=0.050u
.param VDD_VAL=1.1

.subckt INV_X1 A ZN VDD VSS
Mp ZN A VDD VDD pmos W=WP L=LL
Mn ZN A VSS VSS nmos W=WN L=LL
.ends

.subckt NAND2_X1 A1 A2 ZN VDD VSS
Mp1 ZN A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 VDD VDD pmos W=WP L=LL
Mn1 ZN A1 n1 VSS nmos W=WN L=LL
Mn2 n1 A2 VSS VSS nmos W=WN L=LL
.ends

.subckt NOR2_X1 A1 A2 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 n1 VDD pmos W=WP L=LL
Mn1 ZN A1 VSS VSS nmos W=WN L=LL
Mn2 ZN A2 VSS VSS nmos W=WN L=LL
.ends

.subckt AND2_X1 A1 A2 ZN VDD VSS
X1 A1 A2 nb VDD VSS NAND2_X1
X2 nb ZN VDD VSS INV_X1
.ends

.subckt OR2_X1 A1 A2 ZN VDD VSS
X1 A1 A2 nb VDD VSS NOR2_X1
X2 nb ZN VDD VSS INV_X1
.ends

.subckt NAND3_X1 A1 A2 A3 ZN VDD VSS
Mp1 ZN A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 VDD VDD pmos W=WP L=LL
Mp3 ZN A3 VDD VDD pmos W=WP L=LL
Mn1 ZN A1 n1 VSS nmos W=WN L=LL
Mn2 n1 A2 n2 VSS nmos W=WN L=LL
Mn3 n2 A3 VSS VSS nmos W=WN L=LL
.ends

.subckt OR3_X1 A1 A2 A3 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 nb A3 n2 VDD pmos W=WP L=LL
Mn1 nb A1 VSS VSS nmos W=WN L=LL
Mn2 nb A2 VSS VSS nmos W=WN L=LL
Mn3 nb A3 VSS VSS nmos W=WN L=LL
Xi nb ZN VDD VSS INV_X1
.ends

.subckt OR4_X1 A1 A2 A3 A4 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 n3 A3 n2 VDD pmos W=WP L=LL
Mp4 nb A4 n3 VDD pmos W=WP L=LL
Mn1 nb A1 VSS VSS nmos W=WN L=LL
Mn2 nb A2 VSS VSS nmos W=WN L=LL
Mn3 nb A3 VSS VSS nmos W=WN L=LL
Mn4 nb A4 VSS VSS nmos W=WN L=LL
Xi nb ZN VDD VSS INV_X1
.ends

.subckt NOR4_X1 A1 A2 A3 A4 ZN VDD VSS
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n2 A2 n1 VDD pmos W=WP L=LL
Mp3 n3 A3 n2 VDD pmos W=WP L=LL
Mp4 ZN A4 n3 VDD pmos W=WP L=LL
Mn1 ZN A1 VSS VSS nmos W=WN L=LL
Mn2 ZN A2 VSS VSS nmos W=WN L=LL
Mn3 ZN A3 VSS VSS nmos W=WN L=LL
Mn4 ZN A4 VSS VSS nmos W=WN L=LL
.ends

.subckt AOI21_X1 A B1 B2 ZN VDD VSS
* ZN = !(A + (B1*B2))
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 ZN B1 n1 VDD pmos W=WP L=LL
Mp3 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A VSS VSS nmos W=WN L=LL
Mn2 ZN B1 n2 VSS nmos W=WN L=LL
Mn3 n2 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt OAI21_X1 A B1 B2 ZN VDD VSS
* ZN = !(A * (B1+B2))
Mp1 ZN A VDD VDD pmos W=WP L=LL
Mp2 n1 B1 VDD VDD pmos W=WP L=LL
Mp3 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A n2 VSS nmos W=WN L=LL
Mn2 n2 B1 VSS VSS nmos W=WN L=LL
Mn3 n2 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt AOI22_X1 A1 A2 B1 B2 ZN VDD VSS
* ZN = !((A1*A2) + (B1*B2))
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 n1 A2 VDD VDD pmos W=WP L=LL
Mp3 ZN B1 n1 VDD pmos W=WP L=LL
Mp4 ZN B2 n1 VDD pmos W=WP L=LL
Mn1 ZN A1 n2 VSS nmos W=WN L=LL
Mn2 n2 A2 VSS VSS nmos W=WN L=LL
Mn3 ZN B1 n3 VSS nmos W=WN L=LL
Mn4 n3 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt OAI22_X1 A1 A2 B1 B2 ZN VDD VSS
* ZN = !((A1+A2) * (B1+B2))
Mp1 n1 A1 VDD VDD pmos W=WP L=LL
Mp2 ZN A2 n1 VDD pmos W=WP L=LL
Mp3 n2 B1 VDD VDD pmos W=WP L=LL
Mp4 ZN B2 n2 VDD pmos W=WP L=LL
Mn1 ZN A1 n3 VSS nmos W=WN L=LL
Mn2 ZN A2 n3 VSS nmos W=WN L=LL
Mn3 n3 B1 VSS VSS nmos W=WN L=LL
Mn4 n3 B2 VSS VSS nmos W=WN L=LL
.ends

.subckt XOR2_X1 A B Z VDD VSS
* Static restoring 12T CMOS XOR: Z = !((A*B) + (!A*!B)) = (A*!B) + (!A*B)
Xi1 A na VDD VSS INV_X1
Xi2 B nb VDD VSS INV_X1
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 Z nb n1 VDD pmos W=WP L=LL
Mp3 n2 na VDD VDD pmos W=WP L=LL
Mp4 Z B n2 VDD pmos W=WP L=LL
Mn1 Z A n3 VSS nmos W=WN L=LL
Mn2 n3 B VSS VSS nmos W=WN L=LL
Mn3 Z na n4 VSS nmos W=WN L=LL
Mn4 n4 nb VSS VSS nmos W=WN L=LL
.ends

.subckt XNOR2_X1 A B ZN VDD VSS
Xx A B z VDD VSS XOR2_X1
Xi z ZN VDD VSS INV_X1
.ends

.subckt FA_X1 A B CI CO S VDD VSS
* Standard 28T static CMOS mirror full adder
Mp1 n1 A VDD VDD pmos W=WP L=LL
Mp2 n1 B VDD VDD pmos W=WP L=LL
Mp3 cob CI n1 VDD pmos W=WP L=LL
Mp4 n2 A VDD VDD pmos W=WP L=LL
Mp5 cob B n2 VDD pmos W=WP L=LL
Mn1 n3 A VSS VSS nmos W=WN L=LL
Mn2 n3 B VSS VSS nmos W=WN L=LL
Mn3 cob CI n3 VSS nmos W=WN L=LL
Mn4 n4 A VSS VSS nmos W=WN L=LL
Mn5 cob B n4 VSS nmos W=WN L=LL
Xic cob CO VDD VSS INV_X1
Mp6 p1 A VDD VDD pmos W=WP L=LL
Mp7 p1 B VDD VDD pmos W=WP L=LL
Mp8 p1 CI VDD VDD pmos W=WP L=LL
Mp9 sb cob p1 VDD pmos W=WP L=LL
Mp10 p2 A VDD VDD pmos W=WP L=LL
Mp11 p2 B p2b VDD pmos W=WP L=LL
Mp12 sb CI p2b VDD pmos W=WP L=LL
Mn6 m1 A VSS VSS nmos W=WN L=LL
Mn7 m1 B VSS VSS nmos W=WN L=LL
Mn8 m1 CI VSS VSS nmos W=WN L=LL
Mn9 sb cob m1 VSS nmos W=WN L=LL
Mn10 m2 A VSS VSS nmos W=WN L=LL
Mn11 m3 B m2 VSS nmos W=WN L=LL
Mn12 sb CI m3 VSS nmos W=WN L=LL
Xis sb S VDD VSS INV_X1
.ends

* ==============================================================================
* 4-2 Compressor Subcircuits (Exact, Baselines, and Proposed Dual-Polarity Cells)
* ==============================================================================
.subckt cell_exact_42 x1 x2 x3 x4 s c VDD VSS
X1 x1 x2 x3 co s1 VDD VSS FA_X1
X2 s1 x4 vss_tied c s VDD VSS FA_X1
Rtie vss_tied VSS 1
.ends

.subckt cell_momeni_d2 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 nx12 VDD VSS XNOR2_X1
X1 x3 x4 nx34 VDD VSS XNOR2_X1
X2 nx12 nx34 s VDD VSS OR2_X1
X3 x1 x2 o12 VDD VSS OR2_X1
X4 x3 x4 o34 VDD VSS OR2_X1
X5 o12 o34 c VDD VSS AND2_X1
.ends

.subckt cell_vk17 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 w1 VDD VSS AND2_X1
X1 x3 x4 w2 VDD VSS AND2_X1
X2 x1 x2 p1 VDD VSS XOR2_X1
X3 x3 x4 p2 VDD VSS XOR2_X1
X4 w1 w2 w12 VDD VSS AND2_X1
X5 p1 p2 w12 s VDD VSS OR3_X1
X6 w1 w2 c VDD VSS OR2_X1
.ends

.subckt cell_esposito_4g x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 np1 np2 s VDD VSS NAND2_X1
X3 np1 np2 c VDD VSS NOR2_X1
.ends

.subckt cell_park_nc x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 x3 x4 s VDD VSS OR4_X1
X1 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X2 b2 c VDD VSS INV_X1
.ends

.subckt cell_minac37 x1 x2 x3 x4 s c VDD VSS
X0 x2 x3 n4 VDD VSS NOR2_X1
X1 x1 x4 n5 VDD VSS NOR2_X1
X2 n4 n5 c VDD VSS NOR2_X1
X3 c n4 n5 s VDD VSS AOI21_X1
.ends

.subckt cell_minac10 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 n4 VDD VSS NOR2_X1
X1 x1 x2 x3 x4 n5 VDD VSS AOI22_X1
X2 n5 x3 x4 n6 VDD VSS OAI21_X1
X3 n5 n4 n6 c VDD VSS OAI21_X1
X4 n4 n6 n5 c s VDD VSS AOI22_X1
.ends

.subckt cell_minac1 x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 x3 x4 n4 VDD VSS NOR4_X1
X1 x1 x4 x2 x3 n5 VDD VSS OAI22_X1
X2 x1 x4 x2 x3 n6 VDD VSS AOI22_X1
X3 n5 n6 c VDD VSS NAND2_X1
X4 n4 c n5 n6 s VDD VSS OAI22_X1
.ends

.subckt cell_dpac_nh x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 np1 np2 c VDD VSS NOR2_X1
X4 np1 np2 c b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_ph_30t x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 b2 np1 np2 c VDD VSS OAI21_X1
X4 np1 np2 c b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_ph x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 np1 np2 m VDD VSS NOR2_X1
X4 b2 np1 np2 c VDD VSS OAI21_X1
X5 np1 np2 m b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_pa x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X2 b2 x3 x4 n6 VDD VSS OAI21_X1
X3 np1 n6 m VDD VSS NOR2_X1
X4 b2 np1 n6 c VDD VSS OAI21_X1
X5 np1 n6 m b2 s VDD VSS AOI22_X1
.ends

.subckt cell_dpac_na x1 x2 x3 x4 s c VDD VSS
X0 x1 x2 np1 VDD VSS NOR2_X1
X1 x3 x4 np2 VDD VSS NOR2_X1
X2 x1 x2 x3 x4 b2 VDD VSS AOI22_X1
X3 b2 x3 x4 n6 VDD VSS OAI21_X1
X4 np1 np2 m VDD VSS NOR2_X1
X5 np2 np1 b2 c VDD VSS AOI21_X1
X6 np1 n6 m b2 s VDD VSS AOI22_X1
.ends

Vdd vdd 0 DC 1.1
Vss vss 0 DC 0
Vx1 x1 0 DC 1.100
Vx2 x2 0 PWL(0 1.100 0.300n 1.100 0.320n 0.000 1.000n 0.000)
Vx3 x3 0 DC 0.000
Vx4 x4 0 DC 0.000
Xdut x1 x2 x3 x4 s c vdd vss cell_dpac_ph_30t
* FO4 load = 4 x INV_X1
Xls1 s ds1 vdd vss INV_X1
Xls2 s ds2 vdd vss INV_X1
Xls3 s ds3 vdd vss INV_X1
Xls4 s ds4 vdd vss INV_X1
Xlc1 c dc1 vdd vss INV_X1
Xlc2 c dc2 vdd vss INV_X1
Xlc3 c dc3 vdd vss INV_X1
Xlc4 c dc4 vdd vss INV_X1
.tran 1p 0.85n 0 1p
.control
run
set wr_vecnames
set wr_singlescale
wrdata F:/SCI_Q2_IC_Paper/eda/spice_runs/glitch_1100_to_1000_dpac_ph_30t.dat v(s) v(c) i(Vdd)
quit
.endc
.end
