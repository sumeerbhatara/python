//*#*********************************************************************************************************************/
//*# FILENAME         : antilog2.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED DATE    : 29-FEB-2020                                            */
//*# DESIGN           : Module to generate the decompressed 29-bit magnitude from 8-bit log2 value  */
//*#                  : Input range : eeeeemmm  (8 bits = 5bits(L2_EXP) + 3 bits(L2_MANTISSA))*/
//*#                  : Output range :  29-bit magnitude   */ All intermediate values are 32 bits long 
//*#                  : 1 clock latency between input and output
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

module antilog2
#(
 parameter INW  =8, 
 parameter OPW  =29
)
(
	input		            clk,
	input                   rstb,
	input  wire [INW-1:0]	DIN,
	output reg	[OPW-1:0]	DOUT
);

  localparam DENORM_FACTOR 	= 4'hE;	  		// (2**-28)-(2**-31) * 2^32

// Comprises 2 main blocks: barrel shifter & LUT

reg	 [31:0]  	antilog2;		// Using 32 bit antilog value before denormalizing
reg  [4:0]	    shift_count; 	// 5bits(L2_EXP)

wire [63:0]     tmp1;           // Width = 1bit(for 1'b1)  + 32(antilog2) + max(shift_count = 31(normalized in log))
wire [31:0]     antilog_denorm; // Choosing bus width based on max permissible value


assign tmp1	 = ({1'b1, antilog2}  <<  shift_count);
assign antilog_denorm = tmp1[63:32] + DENORM_FACTOR; 

always @(posedge clk or negedge rstb) 					
begin
  if(!rstb) 
  begin
    DOUT 		<= {OPW{1'b0}};
    shift_count	<= 5'h0;
  end
  else
  begin
  	DOUT 		<=	antilog_denorm[31:3];
	shift_count	<=	DIN[7:3]; 
  end
end


//LUT for one octave of antilog 
// The equation is: output = (2^(input/(2^3))-1) * 2^32 (Expressing using 32 bits)

always @(posedge clk or negedge rstb) 					
begin
  if(!rstb)	antilog2	<=	32'h0;
  else
  begin
    case (DIN[2:0])
 	3'd0:	antilog2	<=	32'h0;
	3'd1:	antilog2	<=	32'h172B_83C8;
	3'd2:	antilog2	<=	32'h306F_E0A3;
	3'd3:	antilog2	<=	32'h4BFD_AD53;
	3'd4:	antilog2	<=	32'h6A09_E668;
	3'd5:	antilog2	<=	32'h8ACE_5423;
	3'd6:	antilog2	<=	32'hAE89_F996;
	3'd7:	antilog2	<=	32'hD581_8DD0;
    endcase
  end
end

endmodule
