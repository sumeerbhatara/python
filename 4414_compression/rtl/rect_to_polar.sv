//*#*********************************************************************************************************************/
//*# FILENAME         : rect_to_polar.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED BY      : Viji Kumar (consultant-1@steradiansemi.com)                       */
//*# MODIFIED DATE    : 28-JAN-2020                                            */
//*# DESIGN           : Module to convert complex number from rectangular (Cartesian coordinate) form into     */
//*#                  : magnitude and phase(Polar coordinate). Implementation done using CORDIC algorithm */
//*#                  : Output Magnitude contains CORDIC gain factor in it, it is handled in log2 */
//*#                  : Output Phase : Normalized output 00 ... FF
//*#				  : 4 Stage Pipleline introduced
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

module rect_to_polar
#(
 parameter INW  =32,
 parameter MAGW =30,
 parameter PHW  =8
)
(
  input   wire                      clock,
  input   wire                      rstb,

  input   wire signed [INW-1:0]     rect_i,
  input   wire signed [INW-1:0]     rect_q,
  output  reg         [MAGW-1:0]    polar_mag,
  output  reg         [PHW-1:0]     polar_phase
);

  localparam iteration = 10;
  localparam OPW       = INW+2;         // Operating width
  localparam SIGNBIT   = 1;             // Sign bit
  localparam OP_PHW    = 13 + SIGNBIT;  // Operating width for Phase calculation Min 13 determined by cumulative sum of the phases
  localparam NORM_PHW  = 24;            // Max value is 0x400000 ((pi*2^11 + pi*2^11)/2 ) * (INV_PI *2^11)
  localparam SIGNIFICANT_BITS = 11;      // Number of significant bits used for arctan values and for all fixed values (* 2^11)
  localparam INV_PI    = 10'h28B;       // (1/PI)*2^11
  localparam INV_PI_W  = 11;             // No. of fractional digits in the INV_PI constant
  localparam MULT_SIGNIFICANT_BITS = 2*SIGNIFICANT_BITS;
  
  reg signed [OPW-1 : 0]      calc_i  [iteration-1 : 0];
  reg signed [OPW-1 : 0]      calc_q  [iteration-1 : 0];
  reg signed [OP_PHW-1 : 0]   calc_ph [iteration-1 : 0];
  reg signed [NORM_PHW-1 : 0] polar_phase_norm; 
 
  reg 	signed  [OPW-1 : 0]		calc_i_shifted [iteration-2 : 0];
  reg 	signed  [OPW-1 : 0]		calc_q_shifted [iteration-2 : 0];
  wire	signed  [OP_PHW-1 : 0]	calc_ph_saturate;


  always @(posedge clock or negedge rstb)
  begin
    if(~rstb )
    begin
      polar_mag   <= {MAGW{1'b0}};
      polar_phase <= {PHW{1'b0}};
    end
    else
    begin
      polar_mag   <= calc_i[iteration -1] >>> (OPW - MAGW -1) ; // Magnitude is sign free, Hence avoiding 1 shift
      polar_phase <= polar_phase_norm >>> 14; // Getting only 8 bits from 22 bits
    end
  end

// When the cumulative phase is >PI or < -PI, then saturate to PI or -PI respectively
  assign calc_ph_saturate = (calc_ph[iteration -1] > $signed({{(OP_PHW-13){1'b0}}, 13'h1922})) ? ({{(OP_PHW-14){1'b0}}, 14'h1922}) : 
                            (calc_ph[iteration -1] < $signed({{(OP_PHW-14){1'b1}}, 14'h26DF})) ? ({{(OP_PHW-14){1'b1}}, 14'h26DF}) : calc_ph[iteration -1];


// Normalising the cumulative polar phase to 8 bits : 00 ... FF
// (calc_ph + pi)/ (2*pi)
//  Normalised value = (calc_ph + (pi*2^11) / 2 ) * (INV_PI * 2^11) -->  22 bit result max


  always @(posedge clock or negedge rstb)
  begin
    if(~rstb )
	begin
	  polar_phase_norm <= {NORM_PHW{1'b0}}; 
	end
	else
	begin
      polar_phase_norm <= ((({{(NORM_PHW - OP_PHW){calc_ph_saturate[OP_PHW-1]}}, calc_ph_saturate} + {{(NORM_PHW-13){1'b0}}, 13'h1922}) >>> 1) * INV_PI);
	end
  end

// Pipeline Stage 1 (Iteration 0)
// calc_ph[i] is OP_PHW bits wide, but contains on 11 significant bits. (2^11 shift only)
// The rest of the bits are reserve bits for increase in size during cumulative phase accumulation

  always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[0]  <= {OPW{1'b0}};
      calc_q[0]  <= {OPW{1'b0}};
      calc_ph[0] <= {OP_PHW{1'b0}};
    end
    else
    if(rect_q[INW-1])
      begin
      // MSB of rect_q = 1 -> Negative Phase
      // Rotate original complex number by +90(PI/2)
      // Negate rect_q, swap rect_i and rect_q

        calc_i[0]  <=  (-rect_q);  
        calc_q[0]  <=  ( rect_i);  
        calc_ph[0] <=  {{(OP_PHW-13){1'b1}}, 13'h136F}; // -PI/2 = -1.570796 radians * 2^11 
      end
    else
    begin
      // MSB of rect_q = 0 -> Positive Phase
      // Rotate original complex number by -90(-PI/2)
      // Negate rect_i, swap rect_i and rect_q

        calc_i[0]  <=  ( rect_q);  
        calc_q[0]  <=  (-rect_i); 
        calc_ph[0] <=  {{(OP_PHW-13){1'b0}}, 13'hC91}; // PI/2 = 1.570796 radians * 2^11
    end 
  end

  genvar i;

  for(i=0; i< (iteration-1); i=i+1)
  begin
    always_comb
    begin
      // Shifted variables
      calc_i_shifted[i] = $signed(calc_i[i])  >>> i;
      calc_q_shifted[i] = $signed(calc_q[i])  >>> i;
    end
  end   
  
// (Iteration 1,2)
  for(i=0; i<=1; i=i+1)
  begin
    always_comb
    begin
	  
      if(calc_q[i] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else
      begin

        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end
    end
  end

// Pipeline Stage 2 (Iteration 3)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[3]  <= {OPW{1'b0}};
      calc_q[3]  <= {OPW{1'b0}};
      calc_ph[3] <= {OP_PHW{1'b0}};
    end
    else
    begin         
      if(calc_q[2] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[3]  <= calc_i[2] - calc_q_shifted[2]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[3]  <= calc_q[2] + calc_i_shifted[2]; 

        calc_ph[3] <=  calc_ph[2] - arctan(2);
      end
      else
      begin

        calc_i[3]  <= calc_i[2] + calc_q_shifted[2]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[3]  <= calc_q[2] - calc_i_shifted[2]; 

        calc_ph[3] <= calc_ph[2] + arctan(2);
      end
    end
  end


// (Iteration 4,5)
  for(i=3; i<=4; i=i+1)
  begin
    always_comb
    begin
	  
      if(calc_q[i] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else
      begin

        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end
    end
  end

// Pipeline Stage 3 (Iteration 6)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[6]  <= {OPW{1'b0}};
      calc_q[6]  <= {OPW{1'b0}};
      calc_ph[6] <= {OP_PHW{1'b0}};
    end
    else
    begin         
      if(calc_q[5] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[6]  <= calc_i[5] - calc_q_shifted[5]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[6]  <= calc_q[5] + calc_i_shifted[5]; 

        calc_ph[6] <=  calc_ph[5] - arctan(5);
      end
      else
      begin

        calc_i[6]  <= calc_i[5] + calc_q_shifted[5]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[6]  <= calc_q[5] - calc_i_shifted[5]; 

        calc_ph[6] <= calc_ph[5] + arctan(5);
      end
    end
  end

// (Iteration 7,8)
  for(i=6; i<=7  ; i=i+1)
  begin
    always_comb
    begin
	  
      if(calc_q[i] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else
      begin

        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end
    end
  end

// Pipeline Stage 4 (Iteration 9)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[9]  <= {OPW{1'b0}};
      calc_q[9]  <= {OPW{1'b0}};
      calc_ph[9] <= {OP_PHW{1'b0}};
    end
    else
    begin         
      if(calc_q[8] [OPW-1]) // If Phase from previous iteration is negative
      begin

        calc_i[9]  <= calc_i[8] - calc_q_shifted[8]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[9]  <= calc_q[8] + calc_i_shifted[8]; 

        calc_ph[9] <=  calc_ph[8] - arctan(8);
      end
      else
      begin

        calc_i[9]  <= calc_i[8] + calc_q_shifted[8]; // Multiplication with 1+jk -> rotation by arctan(k)

        calc_q[9]  <= calc_q[8] - calc_i_shifted[8]; 

        calc_ph[9] <= calc_ph[8] + arctan(8);
      end
    end
  end

  function automatic [OP_PHW-1 : 0] arctan;
  input [3:0] i;
  case(i)
  // 11 bit arctan values sufficient
  // Note : the given values are in Radians
  //These values are cumulatively accumulated to the OP_PHW bitwide calc_ph, so function gives OP_PHW bit result
  //											   // Radians      = 11 bit representation
  4'd0:  arctan = {{(OP_PHW-11){1'b0}}, 11'd1608}; // 0.785398163  = 11'h0648 
  4'd1:  arctan = {{(OP_PHW-11){1'b0}}, 11'd950};  // 0.463647609  = 11'h03B6
  4'd2:  arctan = {{(OP_PHW-11){1'b0}}, 11'd502};  // 0.244978663  = 11'h01F6
  4'd3:  arctan = {{(OP_PHW-11){1'b0}}, 11'd255};  // 0.124354995  = 11'h00FF
  4'd4:  arctan = {{(OP_PHW-11){1'b0}}, 11'd128};  // 0.06241881   = 11'h0080
  4'd5:  arctan = {{(OP_PHW-11){1'b0}}, 11'd64};   // 0.031239833  = 11'h0040
  4'd6:  arctan = {{(OP_PHW-11){1'b0}}, 11'd32};   // 0.015623729  = 11'h0020
  4'd7:  arctan = {{(OP_PHW-11){1'b0}}, 11'd16};   // 0.007812341  = 11'h0010
  4'd8:  arctan = {{(OP_PHW-11){1'b0}}, 11'd8};    // 0.00390623   = 11'h0008
  4'd9:  arctan = {{(OP_PHW-11){1'b0}}, 11'd4};    // 0.001953123  = 11'h0004
  4'd10: arctan = {{(OP_PHW-11){1'b0}}, 11'd2};    // 0.000976562  = 11'h0002
  default: arctan = {{(OP_PHW-11){1'b0}}, 11'd0};                  
  endcase
  endfunction

endmodule
