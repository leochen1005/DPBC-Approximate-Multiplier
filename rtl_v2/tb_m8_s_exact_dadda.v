`timescale 1ns/1ps
module tb;
    reg [7:0] a, b;
    wire [15:0] p;
    integer i, j, fd;
    m8_s_exact_dadda dut (.a(a), .b(b), .p(p));
    initial begin
        fd = $fopen("F:/SCI_Q2_IC_Paper/rtl_v2/out_m8_s_exact_dadda.txt", "w");
        for (i = 0; i < 256; i = i + 1) begin
            for (j = 0; j < 256; j = j + 1) begin
                a = i[7:0]; b = j[7:0];
                #1;
                $fwrite(fd, "%0d\n", p);
            end
        end
        $fclose(fd);
        $finish;
    end
endmodule
