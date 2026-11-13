`timescale 1ns/1ps
module tb_aes_bidir_eq;
  reg [31:0] x; wire [31:0] y; integer i, errors;
  reg dec;
  reg [64:0] mem [0:4063];
  aes_bidir_eq dut(.dec(dec), .x(x), .y(y));
  initial begin
    $readmemh("aes_bidir_eq.vec", mem);
    errors = 0;
    for (i = 0; i < 4064; i = i + 1) begin
      dec = mem[i][64]; x = mem[i][63:32]; #1;
      if (y !== mem[i][31:0]) errors = errors + 1;
    end
    if (errors == 0) $display("PASS aes_bidir_eq 4064 vectors");
    else $display("FAIL aes_bidir_eq %0d errors", errors);
    $finish;
  end
endmodule
