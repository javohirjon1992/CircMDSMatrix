`timescale 1ns/1ps
module tb_ym_c4s_fwd_slp;
  reg [31:0] x; wire [31:0] y; integer i, errors;
  reg [63:0] mem [0:2031];
  ym_c4s_fwd_slp dut(.x(x), .y(y));
  initial begin
    $readmemh("ym_c4s_fwd_slp.vec", mem);
    errors = 0;
    for (i = 0; i < 2032; i = i + 1) begin
      x = mem[i][63:32]; #1;
      if (y !== mem[i][31:0]) errors = errors + 1;
    end
    if (errors == 0) $display("PASS ym_c4s_fwd_slp 2032 vectors");
    else $display("FAIL ym_c4s_fwd_slp %0d errors", errors);
    $finish;
  end
endmodule
