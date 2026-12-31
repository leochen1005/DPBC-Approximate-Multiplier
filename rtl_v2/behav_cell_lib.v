`timescale 1ns/1ps
module exact_ha (input wire a, b, output wire s, c); assign s = a ^ b; assign c = a & b; endmodule
module exact_fa (input wire a, b, cin, output wire s, cout); assign s = a ^ b ^ cin; assign cout = (a & b) | (b & cin) | (a & cin); endmodule
module exact_comp42 (input wire x1, x2, x3, x4, cin, output wire s, c, cout);
    wire s1; exact_fa u1 (.a(x1),.b(x2),.cin(x3),.s(s1),.cout(cout)); exact_fa u2 (.a(s1),.b(x4),.cin(cin),.s(s),.cout(c));
endmodule
module momeni_d2 (input wire x1, x2, x3, x4, output wire s, c);
    assign s = (~(x1 ^ x2)) | (~(x3 ^ x4)); assign c = (x1 | x2) & (x3 | x4);
endmodule
module yang1 (input wire x1, x2, x3, x4, output wire s, c);
    wire p1=x1^x2, p2=x3^x4, g1=x1&x2, g2=x3&x4; assign s=(p1^p2)|(g1&g2); assign c=g1|g2|(p1&p2);
endmodule
module vk17 (input wire x1, x2, x3, x4, output wire s, c);
    wire w1=x1&x2, w2=x3&x4; assign s=(x1^x2)|(x3^x4)|(w1&w2); assign c=w1|w2;
endmodule
module esposito_4g (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4); assign s=~(np1&np2); assign c=~(np1|np2);
endmodule
module sabetzadeh19 (input wire x1, x2, x3, x4, output wire s, c);
    assign s=1'b1; assign c=(x4&(x1|x3))|(x1&x3);
endmodule
module park_nc (input wire x1, x2, x3, x4, output wire s, c);
    assign s=x1|x2|x3|x4; assign c=(x1&x2)|(x3&x4);
endmodule
module park_pc (input wire x1, x2, x3, x4, output wire s, c);
    assign s=x1|x2|x3|x4; assign c=(x1&x2)|(x2&x3)|(x2&x4)|(x3&x4);
endmodule
module minac37 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x2|x3), n5=~(x1|x4); assign c=~(n4|n5); assign s=~(c|(n4&n5));
endmodule
module minac10 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x1|x2), n5=~((x1&x2)|(x3&x4)), n6=~(n5&(x3|x4));
    assign c=~(n5&(n4|n6)); assign s=~((n4&n6)|(n5&c));
endmodule
module minac1 (input wire x1, x2, x3, x4, output wire s, c);
    wire n4=~(x1|x2|x3|x4), n5=~((x1|x4)&(x2|x3)), n6=~((x1&x4)|(x2&x3));
    assign c=~(n5&n6); assign s=~((n4|c)&(n5|n6));
endmodule
module sadeghi24 (input wire x1, x2, x3, x4, output wire s, c);
    assign s=1'b1; assign c=(x1&x3)|x2;
endmodule
module dpac_nh (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4));
    assign c=~(np1|np2); assign s=~((np1&np2)|(c&b2));
endmodule
module dpac_ph_30t (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4));
    assign c=~((np1|np2)&b2); assign s=~((np1&np2)|(c&b2));
endmodule
module dpac_ph (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4)), m=~(np1|np2);
    assign c=~((np1|np2)&b2); assign s=~((np1&np2)|(m&b2));
endmodule
module dpac_pa (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), b2=~((x1&x2)|(x3&x4)), n6=~(b2&(x3|x4)), m=~(np1|n6);
    assign c=~((np1|n6)&b2); assign s=~((np1&n6)|(m&b2));
endmodule
module dpac_na (input wire x1, x2, x3, x4, output wire s, c);
    wire np1=~(x1|x2), np2=~(x3|x4), b2=~((x1&x2)|(x3&x4)), n6=~(b2&(x3|x4)), m=~(np1|np2);
    assign c=~(np2|(np1&b2)); assign s=~((np1&n6)|(m&b2));
endmodule
