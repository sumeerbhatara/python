//*#*********************************************************************************************************************/
//*# FILENAME         : decompress_8bit.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED BY      : Viji Kumar (consultant-1@steradiansemi.com)                       */
//*# MODIFIED DATE    : 30-NOV-2019                                            */
//*# DESIGN           : Wrapper to instantiate the polar_to_rect and antilog2 modules      */
//*#                  : Input  :  Compressed Magnitude(log2 ) and Phase Value */
//*#                  : Output :  Complex I and Q (Rectangular coordinates)   */
//*#                  : 
//*#                  :                    */
//*#*********************************************************************************************************************/
//*#                                                            */
//*# STATEMENT OF USE                                                    */
//*#                                                            */
//*# This file contains confidential and proprietary information of Steradian Semiconductors (http://steradiansemi.com)    */
//*# No part of this file may be reproduced, transmitted, transcribed,                            */
//*# stored in a retrieval system, or translated into any human or computer                        */
//*# language, in any form or by any means, electronic, mechanical, magnetic,                        */
//*# optical, chemical, manual, or otherwise, without the prior written permission of Steradian Semiconductors.        */

module decompress_8bit
#(
 parameter PHASE_INW   =8,
 parameter ANTILOG_INW =8,
 parameter MAGW        =29,
 parameter DECOMP_OPW  =32
)
(
	input                                clk,
    input                                rstb,
	input  wire signed [ANTILOG_INW-1:0] decompress_in_log2value,
	input  wire signed [PHASE_INW-1:0]   decompress_in_phase,
	output wire signed [DECOMP_OPW-1:0]  decompress_out_i,
	output wire signed [DECOMP_OPW-1:0]  decompress_out_q
);

  wire [MAGW-1 :0]      magnitude;
  wire [DECOMP_OPW-1:0] cos_output;
  wire [DECOMP_OPW-1:0] sin_output;

  reg  [PHASE_INW-1 :0]  decompress_phase_out;
  reg  [PHASE_INW-1 :0]  decompress_phase_latency1;

// Assignment of outputs
  assign decompress_out_i = cos_output;
  assign decompress_out_q = sin_output;

// Instance of antilog2 module to decompress the log2 Value
antilog2
#(
 .INW(ANTILOG_INW),
 .OPW(MAGW)
)
u_antilog2
(
	.clk(clk),
	.rstb(rstb),
	.DIN(decompress_in_log2value),
	.DOUT(magnitude)
);

// Instance of polar_to_rect to calculate the I & Q based on magnitude and phase value
polar_to_rect
#(
 .OP_W(DECOMP_OPW),
 .MAGW(MAGW),
 .PHW(PHASE_INW)
)
u_polar_to_rect
(
  .clock(clk),
  .rstb(rstb),
  .polar_mag(magnitude), 
  .polar_phase(decompress_phase_out),
  .rect_i(cos_output),
  .rect_q(sin_output)
);

  always @(posedge clk or negedge rstb)
  begin
    if(~rstb )
	begin
	  decompress_phase_out		<= {PHASE_INW{1'b0}};
      decompress_phase_latency1 <= {PHASE_INW{1'b0}};
	end
	else
	begin
	  decompress_phase_latency1 <= decompress_in_phase; // Delaying for latency
	  decompress_phase_out 		<= decompress_phase_latency1;
	end
  end

endmodule
