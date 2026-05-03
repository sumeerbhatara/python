//*#*********************************************************************************************************************/
//*# FILENAME         : log2.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED BY      : Viji Kumar (consultant-1@steradiansemi.com)                       */
//*# MODIFIED DATE    : 29-FEB-2020                                            */
//*# DESIGN           : Module to generate the compressed log2 (8-bit) value for a given 29-bit input magnitude     */
//*#                  : Input range : (2^-29)......(2^0)  */
//*#                  : Output range : 30-bit Magnitude with Cordic Gain, hence 30 bits  */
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

module log2
#(
 parameter INW  =30, 
 parameter OPW  =8
)
(
	input                        clk,
    input                        rstb,
	input  wire signed [INW-1:0] DIN,

	output wire signed [OPW-1:0] DOUT
);

  localparam INV_CORDIC_GAIN = 16'h9B75;	   // (1/1.64675607) * 2^16
  localparam NORM_FACTOR 	 = 4'hE; 		   // (2**-28)-(2**-31) * 2^32

// Comprises 4 main blocks: priority encoder, barrel shifter, LUT, and adder.
wire [31:0]				encoder_in;
wire [(INW+16)-1 : 0]	DIN_no_gain; 
wire [31:0]				DIN_normalize; 	
wire [31:0] 			tmp1; 	// Width = 32 bits max because shift is ~exponent 

reg	[4:0]	exponent1;
reg	[4:0]	exponent2;
reg	[4:0]	log2_exp;
reg	[6:0]	barrelout;
reg	[31:0]	barrelin;			// Max value possible post addition is 32 bits
reg	[2:0]	log2_mantissa;

assign	DOUT	=	{log2_exp, log2_mantissa};	// Final result: 5bits(L2_EXP) + 3 bits(L2_MANTISSA) = 8 bits out

// Removing CORDIC GAIN from log2 input
// Result is 29+16 bits, retaining only 32 bits of
  assign DIN_no_gain   = (DIN * INV_CORDIC_GAIN)>>>13;

// Normalizing DIN_no_gain for further processing
// This results in a normalized log output
// Zero and negtive values are set to 0
  assign DIN_normalize = (DIN_no_gain[31:0] <= NORM_FACTOR) ? 32'h0 : (DIN_no_gain[31:0] - NORM_FACTOR);


always @(posedge clk or negedge rstb) 	
if(!rstb) 
begin
	exponent2	<=	5'h0;
	log2_exp	<=	5'h0;
	barrelin	<=	32'h0;
end
else		
begin
	exponent2	<=	exponent1 ;
	log2_exp	<=	exponent2;
	barrelin	<=	DIN_normalize;
end

// With 5 bits for exponent1 : 31 is max value(post normalization)
// Shifting such that the highest 1 is in the MSB position(31)
assign tmp1 =	(barrelin << ~exponent1);	// Barrel shifter 

// Considering only 7 Most significant bits (excluding the highest 1 detected)
always @(posedge clk or negedge rstb)
if(!rstb) 
    barrelout <= 7'h0;
else
 	barrelout <= tmp1[30:24];


assign encoder_in = DIN_normalize;

always @(posedge clk or negedge rstb)						// Priority encoder
if(!rstb) exponent1 <= 5'h0;
else
casex (encoder_in)
// ------------------------------exponent1 = exponent *log2(2)-------------------------
	32'b1xxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	31;
	32'b01xx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	30;
	32'b001x_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	29;
	32'b0001_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	28;
	32'b0000_1xxx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	27;
	32'b0000_01xx_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	26;
	32'b0000_001x_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	25;
	32'b0000_0001_xxxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	24;
	32'b0000_0000_1xxx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	23;
	32'b0000_0000_01xx_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	22;
	32'b0000_0000_001x_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	21;
	32'b0000_0000_0001_xxxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	20;
	32'b0000_0000_0000_1xxx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	19;
	32'b0000_0000_0000_01xx_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	18;
	32'b0000_0000_0000_001x_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	17;
	32'b0000_0000_0000_0001_xxxx_xxxx_xxxx_xxxx:	exponent1	<=	16;
	32'b0000_0000_0000_0000_1xxx_xxxx_xxxx_xxxx:	exponent1	<=	15;
	32'b0000_0000_0000_0000_01xx_xxxx_xxxx_xxxx:	exponent1	<=	14;
	32'b0000_0000_0000_0000_001x_xxxx_xxxx_xxxx:	exponent1	<=	13;	
	32'b0000_0000_0000_0000_0001_xxxx_xxxx_xxxx:	exponent1	<=	12;	
	32'b0000_0000_0000_0000_0000_1xxx_xxxx_xxxx:	exponent1	<=	11;	
	32'b0000_0000_0000_0000_0000_01xx_xxxx_xxxx:	exponent1	<=	10;	
	32'b0000_0000_0000_0000_0000_001x_xxxx_xxxx:	exponent1	<=	9;	
	32'b0000_0000_0000_0000_0000_0001_xxxx_xxxx:	exponent1	<=	8;	
	32'b0000_0000_0000_0000_0000_0000_1xxx_xxxx:	exponent1	<=	7;	
	32'b0000_0000_0000_0000_0000_0000_01xx_xxxx:	exponent1	<=	6;	
	32'b0000_0000_0000_0000_0000_0000_001x_xxxx:	exponent1	<=	5;	
	32'b0000_0000_0000_0000_0000_0000_0001_xxxx:	exponent1	<=	4;	
	32'b0000_0000_0000_0000_0000_0000_0000_1xxx:	exponent1	<=	3;	
	32'b0000_0000_0000_0000_0000_0000_0000_01xx:	exponent1	<=	2;	
	32'b0000_0000_0000_0000_0000_0000_0000_001x:	exponent1	<=	1;	
	32'b0000_0000_0000_0000_0000_0000_0000_000x:	exponent1	<=	0;
	
endcase



// The equation is: output = log2(1+input/64)*(2^8)
// For larger tables, better to generate a separate data file using a program

always @(posedge clk or negedge rstb)	
if(!rstb) log2_mantissa <= 3'h0;
else
case (barrelout)

	 7'h0  : log2_mantissa <=  3'h0 ;
	 7'h1  : log2_mantissa <=  3'h0 ;
	 7'h2  : log2_mantissa <=  3'h0 ;
	 7'h3  : log2_mantissa <=  3'h0 ;
	 7'h4  : log2_mantissa <=  3'h0 ;
	 7'h5  : log2_mantissa <=  3'h0 ;
	 7'h6  : log2_mantissa <=  3'h0 ;
	 7'h7  : log2_mantissa <=  3'h0 ;
	 7'h8  : log2_mantissa <=  3'h0 ;
	 7'h9  : log2_mantissa <=  3'h0 ;
	 7'ha  : log2_mantissa <=  3'h0 ;
	 7'hb  : log2_mantissa <=  3'h0 ;
	 7'hc  : log2_mantissa <=  3'h1 ;
	 7'hd  : log2_mantissa <=  3'h1 ;
	 7'he  : log2_mantissa <=  3'h1 ;
	 7'hf  : log2_mantissa <=  3'h1 ;
	 7'h10 : log2_mantissa <=  3'h1 ;
	 7'h11 : log2_mantissa <=  3'h1 ;
	 7'h12 : log2_mantissa <=  3'h1 ;
	 7'h13 : log2_mantissa <=  3'h1 ;
	 7'h14 : log2_mantissa <=  3'h1 ;
	 7'h15 : log2_mantissa <=  3'h1 ;
	 7'h16 : log2_mantissa <=  3'h1 ;
	 7'h17 : log2_mantissa <=  3'h1 ;
	 7'h18 : log2_mantissa <=  3'h1 ;
	 7'h19 : log2_mantissa <=  3'h2 ;
	 7'h1a : log2_mantissa <=  3'h2 ;
	 7'h1b : log2_mantissa <=  3'h2 ;
	 7'h1c : log2_mantissa <=  3'h2 ;
	 7'h1d : log2_mantissa <=  3'h2 ;
	 7'h1e : log2_mantissa <=  3'h2 ;
	 7'h1f : log2_mantissa <=  3'h2 ;
	 7'h20 : log2_mantissa <=  3'h2 ;
	 7'h21 : log2_mantissa <=  3'h2 ;
	 7'h22 : log2_mantissa <=  3'h2 ;
	 7'h23 : log2_mantissa <=  3'h2 ;
	 7'h24 : log2_mantissa <=  3'h2 ;
	 7'h25 : log2_mantissa <=  3'h2 ;
	 7'h26 : log2_mantissa <=  3'h3 ;
	 7'h27 : log2_mantissa <=  3'h3 ;
	 7'h28 : log2_mantissa <=  3'h3 ;
	 7'h29 : log2_mantissa <=  3'h3 ;
	 7'h2a : log2_mantissa <=  3'h3 ;
	 7'h2b : log2_mantissa <=  3'h3 ;
	 7'h2c : log2_mantissa <=  3'h3 ;
	 7'h2d : log2_mantissa <=  3'h3 ;
	 7'h2e : log2_mantissa <=  3'h3 ;
	 7'h2f : log2_mantissa <=  3'h3 ;
	 7'h30 : log2_mantissa <=  3'h3 ;
	 7'h31 : log2_mantissa <=  3'h3 ;
	 7'h32 : log2_mantissa <=  3'h3 ;
	 7'h33 : log2_mantissa <=  3'h3 ;
	 7'h34 : log2_mantissa <=  3'h3 ;
	 7'h35 : log2_mantissa <=  3'h3 ;
	 7'h36 : log2_mantissa <=  3'h4 ;
	 7'h37 : log2_mantissa <=  3'h4 ;
	 7'h38 : log2_mantissa <=  3'h4 ;
	 7'h39 : log2_mantissa <=  3'h4 ;
	 7'h3a : log2_mantissa <=  3'h4 ;
	 7'h3b : log2_mantissa <=  3'h4 ;
	 7'h3c : log2_mantissa <=  3'h4 ;
	 7'h3d : log2_mantissa <=  3'h4 ;
	 7'h3e : log2_mantissa <=  3'h4 ;
	 7'h3f : log2_mantissa <=  3'h4 ;
	 7'h40 : log2_mantissa <=  3'h4 ;
	 7'h41 : log2_mantissa <=  3'h4 ;
	 7'h42 : log2_mantissa <=  3'h4 ;
	 7'h43 : log2_mantissa <=  3'h4 ;
	 7'h44 : log2_mantissa <=  3'h4 ;
	 7'h45 : log2_mantissa <=  3'h4 ;
	 7'h46 : log2_mantissa <=  3'h5 ;
	 7'h47 : log2_mantissa <=  3'h5 ;
	 7'h48 : log2_mantissa <=  3'h5 ;
	 7'h49 : log2_mantissa <=  3'h5 ;
	 7'h4a : log2_mantissa <=  3'h5 ;
	 7'h4b : log2_mantissa <=  3'h5 ;
	 7'h4c : log2_mantissa <=  3'h5 ;
	 7'h4d : log2_mantissa <=  3'h5 ;
	 7'h4e : log2_mantissa <=  3'h5 ;
	 7'h4f : log2_mantissa <=  3'h5 ;
	 7'h50 : log2_mantissa <=  3'h5 ;
	 7'h51 : log2_mantissa <=  3'h5 ;
	 7'h52 : log2_mantissa <=  3'h5 ;
	 7'h53 : log2_mantissa <=  3'h5 ;
	 7'h54 : log2_mantissa <=  3'h5 ;
	 7'h55 : log2_mantissa <=  3'h5 ;
	 7'h56 : log2_mantissa <=  3'h5 ;
	 7'h57 : log2_mantissa <=  3'h5 ;
	 7'h58 : log2_mantissa <=  3'h6 ;
	 7'h59 : log2_mantissa <=  3'h6 ;
	 7'h5a : log2_mantissa <=  3'h6 ;
	 7'h5b : log2_mantissa <=  3'h6 ;
	 7'h5c : log2_mantissa <=  3'h6 ;
	 7'h5d : log2_mantissa <=  3'h6 ;
	 7'h5e : log2_mantissa <=  3'h6 ;
	 7'h5f : log2_mantissa <=  3'h6 ;
	 7'h60 : log2_mantissa <=  3'h6 ;
	 7'h61 : log2_mantissa <=  3'h6 ;
	 7'h62 : log2_mantissa <=  3'h6 ;
	 7'h63 : log2_mantissa <=  3'h6 ;
	 7'h64 : log2_mantissa <=  3'h6 ;
	 7'h65 : log2_mantissa <=  3'h6 ;
	 7'h66 : log2_mantissa <=  3'h6 ;
	 7'h67 : log2_mantissa <=  3'h6 ;
	 7'h68 : log2_mantissa <=  3'h6 ;
	 7'h69 : log2_mantissa <=  3'h6 ;
	 7'h6a : log2_mantissa <=  3'h6 ;
	 7'h6b : log2_mantissa <=  3'h7 ;
	 7'h6c : log2_mantissa <=  3'h7 ;
	 7'h6d : log2_mantissa <=  3'h7 ;
	 7'h6e : log2_mantissa <=  3'h7 ;
	 7'h6f : log2_mantissa <=  3'h7 ;
	 7'h70 : log2_mantissa <=  3'h7 ;
	 7'h71 : log2_mantissa <=  3'h7 ;
	 7'h72 : log2_mantissa <=  3'h7 ;
	 7'h73 : log2_mantissa <=  3'h7 ;
	 7'h74 : log2_mantissa <=  3'h7 ;
	 7'h75 : log2_mantissa <=  3'h7 ;
	 7'h76 : log2_mantissa <=  3'h7 ;
	 7'h77 : log2_mantissa <=  3'h7 ;
	 7'h78 : log2_mantissa <=  3'h7 ;
	 7'h79 : log2_mantissa <=  3'h7 ;
	 7'h7a : log2_mantissa <=  3'h7 ;
	 7'h7b : log2_mantissa <=  3'h7 ;
	 7'h7c : log2_mantissa <=  3'h7 ;
	 7'h7d : log2_mantissa <=  3'h7 ;
	 7'h7e : log2_mantissa <=  3'h7 ;
	 7'h7f : log2_mantissa <=  3'h7 ;

endcase

endmodule
