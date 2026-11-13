`timescale 1ns/1ps
module tb_ym_c4s_bidir_eq;
  reg [31:0] x; wire [31:0] y; integer i, errors;
  reg dec;
  reg [64:0] mem [0:4063];
  ym_c4s_bidir_eq dut(.dec(dec), .x(x), .y(y));
  initial begin
    $readmemh("ym_c4s_bidir_eq.vec", mem);
    errors = 0;
    for (i = 0; i < 4064; i = i + 1) begin
      dec = mem[i][64]; x = mem[i][63:32]; #1;
      if (y !== mem[i][31:0]) errors = errors + 1;
    end
    if (errors == 0) $display("PASS ym_c4s_bidir_eq 4064 vectors");
    else $display("FAIL ym_c4s_bidir_eq %0d errors", errors);
    $finish;
  end
endmodule
