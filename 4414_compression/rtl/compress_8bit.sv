//*#*********************************************************************************************************************/
//*# FILENAME         : compress_8bit.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED BY      : Viji Kumar (consultant-1@steradiansemi.com)                       */
//*# MODIFIED DATE    : 01-NOV-2019                                            */
//*# DESIGN           : Wrapper to instantiate the rect_to_polar and log2 modules      */
//*#                  : Input range  :  Complex number I & Q : Rectangulare coordinates  */
//*#                  : Output range :  Compressed magnitude(log2) and phase   */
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

module compress_8bit
#(
 parameter INW       =32,
 parameter LOG_INW   =30,
 parameter COMP_MAGW =8,
 parameter COMP_PHW  =8
)
(
	input                               clk,
    input                               rstb,
	input  wire signed [INW-1:0]        compress_in_i,
    input  wire signed [INW-1:0]        compress_in_q,
	output wire signed [COMP_MAGW-1:0]  compress_mag_out,
	output reg  signed [COMP_PHW-1:0]   compress_phase_out
);

 reg   signed [COMP_PHW-1:0]    polar_phase_latency_1;

 wire  signed [LOG_INW-1:0]     polar_mag;
 wire  signed [COMP_PHW-1:0]    polar_phase;
 wire  signed [COMP_MAGW-1:0]   log2_out;
 
 assign compress_mag_out   = log2_out;

rect_to_polar
#(
 .INW  (INW),
 .MAGW (LOG_INW),
 .PHW  (COMP_PHW)
)
u_rect_to_polar
(
  .clock(clk),
  .rstb(rstb),
  .rect_i(compress_in_i),
  .rect_q(compress_in_q),
  .polar_mag(polar_mag),
  .polar_phase(polar_phase)
);


log2
#(
 .INW(LOG_INW),
 .OPW(COMP_MAGW)
)
u_log2
(
	.clk(clk),
    .rstb(rstb),
	.DIN(polar_mag),
	.DOUT(log2_out)
);

  always @(posedge clk or negedge rstb)
  begin
    if(~rstb )
	begin
	  polar_phase_latency_1 <= {COMP_PHW{1'b0}}; 
	  compress_phase_out	<= {COMP_PHW{1'b0}};
	end
	else
	begin
	  polar_phase_latency_1 <= polar_phase; 
	  compress_phase_out	<= polar_phase_latency_1;
	end
  end
 
endmodule
