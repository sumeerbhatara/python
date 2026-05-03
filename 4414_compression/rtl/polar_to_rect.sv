//*#*********************************************************************************************************************/
//*# FILENAME         : polar_to_rect.sv                        										*/
//*# AUTHOR           : Viji Kumar (consultant-1@steradiansemi.com)                        */
//*# MODIFIED BY      : Viji Kumar (consultant-1@steradiansemi.com)                       */
//*# MODIFIED DATE    : 28-JAN-2020                                            */
//*# DESIGN           : Module to convert complex number from rectangular Polar coordinate form into     */
//*#                  : Cartesian coordinate. Implementation done using (inverse) CORDIC algorithm */
//*#                  : 4 stage Pipeline implemented for 10 iterations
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

module polar_to_rect
#(
 parameter MAGW =29,
 parameter PHW  =8,
 parameter OP_W =32
)
(
  input   wire                      clock,
  input   wire                      rstb,

  input   wire signed [MAGW-1:0]    polar_mag,
  input   wire        [PHW-1:0]     polar_phase, // Unsigned
  output  reg  signed [OP_W-1:0]    rect_i,
  output  reg  signed [OP_W-1:0]    rect_q
);

  localparam iteration       = 10;
  localparam OPW             = OP_W+1;         // Operating width
  localparam FD	             = 16;             // Number of fractional digits in the calc_i and calc_q values 
  localparam NORM_PHW        = 24;             // Max value is 0x400000 ((pi*2^11 + pi*2^11)/2 ) * (INV_PI *2^11) of rect to polar conversion
  localparam DENORM_CONST    = 12'sh64E;       // (2*PI)/255 *2^16 (declared as signed so that operations where this is used is signed)
  localparam PI_VALUE        = 19'sh3243F;     // PI *2^16         (declared as signed so that operations where this is used is signed)
  localparam PI_VALUE_MINUS  = 19'h4DBC1;      // PI *2^16
  localparam PI_BY_2         = 24'shC91;       // PI/2 *2^11
  localparam PI_BY_2_MINUS   = 24'shFFF36F;    //-PI/2 *2^11
  localparam INV_CORDIC_GAIN = 16'h9B75;	   // (1/1.64675607) * 2^16

  
  reg signed [OPW-1 : 0] 		calc_i				[iteration-1 : 0];
  reg signed [OPW-1 : 0] 		calc_q				[iteration-1 : 0];
  reg signed [NORM_PHW-1 : 0]	phase_diff 			[iteration-1 : 0];     // iteration-2 differences are only valid
  reg signed [NORM_PHW-1 : 0]	calc_ph 			[iteration-1 : 0];
  reg signed [NORM_PHW-1 : 0] 	polar_phase_denorm  [iteration-1 : 0]; 
  reg signed [OPW-1 : 0] 		calc_i_shifted 		[iteration-2 : 0];
  reg signed [OPW-1 : 0] 		calc_q_shifted 		[iteration-2 : 0];
  reg signed [NORM_PHW-1 :0]    phase_diff_pipe 	[iteration-1 : 0];
  reg signed [31:0]			    mag_no_gain_pipe 	[iteration-1 : 0]; // Pipeline for the Gain free Magnitude
  
  wire signed [(OP_W+32)-1 : 0]	rect_i_temp; // 32 bits of mag_no_gain bits (max value) + 1 sign bit
  wire signed [(OP_W+32)-1 : 0]	rect_q_temp;  
  wire signed [NORM_PHW-1 : 0]	polar_phase_denorm_temp; 
  wire signed [NORM_PHW-1 : 0]	polar_phase_denorm_in; 
  wire        [(MAGW+16)-1 : 0] mag_no_gain; 

// Calculating (M* INV_CORDIC_GAIN) to make Magnitude Gain Free
// Getting 32 significant digits from 45 bit result

  assign mag_no_gain   = (polar_mag * INV_CORDIC_GAIN)>>>13;


// Calculating the Output I & Q components from the cosine and sine values
// cosine value = calc_i[n] * (M * INV_CORDIC_GAIN )
// sine value   = calc_q[n] * (M * INV_CORDIC_GAIN ), after n iterations
// where M is the input magnitude polar_mag 
// Using the signed values for final multiplication

  assign rect_i_temp   = ($signed(mag_no_gain_pipe[iteration -1]) * calc_i[iteration-1]) >>> 16;
  assign rect_q_temp   = ($signed(mag_no_gain_pipe[iteration -1]) * calc_q[iteration-1]) >>> 16;

// Getting 32 bits from 37 bit result

  always @(posedge clock or negedge rstb)
  begin
    if(~rstb )
    begin
      rect_i   <= {OPW{1'b0}};
      rect_q   <= {OPW{1'b0}};
    end
    else
    begin
      rect_i   <= rect_i_temp[31:0];
      rect_q   <= rect_q_temp[31:0];
    end
  end
  


// Denormalising the input polar_phase
// Denormalising done with 16 fractional bits, taking only 11 significant bits from the result
  assign polar_phase_denorm_temp = ((polar_phase * DENORM_CONST) - PI_VALUE);
 // assign polar_phase_denorm_in   = polar_phase_denorm_temp[NORM_PHW-1] ? -((-polar_phase_denorm_temp)>>>5) : (polar_phase_denorm_temp >>>5);
   assign polar_phase_denorm_in  = $signed(polar_phase_denorm_temp >>>5);
 


// Pipeline Stage 1 (Iteration 0)	 
// calc_ph[i] is NORM_PHW bits wide, but contains only 11 significant bits. (2^11 shift only)
// The rest of the bits are reserve bits for increase in size during cumulative phase accumulation

  always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[0]     		<= {OPW{1'b0}};
      calc_q[0]     		<= {OPW{1'b0}};
      calc_ph[0]    		<= {NORM_PHW{1'b0}};
	  phase_diff[0] 		<= {NORM_PHW{1'b0}};
      polar_phase_denorm[0] <= {NORM_PHW{1'b0}};
      mag_no_gain_pipe[0]   <= {22{1'b0}};
    end
    else
    begin
      polar_phase_denorm[0] <= polar_phase_denorm_in;
      mag_no_gain_pipe[0]   <= {1'b0, mag_no_gain[31:0]};

      if(polar_phase_denorm_in > PI_BY_2)
      begin
      // Phase > 90 => Start C = 0 + j1
        calc_i[0]     <= {OPW{1'b0}};
        calc_q[0]     <=  {{(OPW-FD){1'b0}}, 1'b1, {FD{1'b0}}}; //'h0_0001_0000 : 1 *2^16, expressing with 16 fractional digits 
        calc_ph[0]    <=  {{(NORM_PHW-19){1'b0}}, PI_BY_2};     // PI/2 radians * 2^11 
		phase_diff[0] <=  polar_phase_denorm_in - PI_BY_2;         // Phase difference for the new calc_ph[0]
      end
      else
	  begin
	    if(polar_phase_denorm_in < PI_BY_2_MINUS)
        begin
        // Phase < -90 => Start C = 0 - j1
          calc_i[0]     <= {OPW{1'b0}};
          calc_q[0]     <=  {{(OPW-FD){1'b1}}, {FD{1'b0}}};       //'h1_FFFF_0000 : -1 *2^16, expressing with 16 fractional digits
          calc_ph[0]    <=  {{(NORM_PHW-19){1'b0}}, PI_BY_2_MINUS}; // -PI/2 radians * 2^11 
		  phase_diff[0] <=  polar_phase_denorm_in - PI_BY_2_MINUS;  // Phase difference for the new calc_ph[0]
        end
        else
        begin
	    // Else => Start C = 1+ j0

          calc_i[0]     <=  {{(OPW-FD-1){1'b0}}, 1'b1, {FD{1'b0}}}; //'h0_0001_0000 : 1 *2^16, expressing with 16 fractional digits
          calc_q[0]     <= {OPW{1'b0}};
          calc_ph[0]    <= {NORM_PHW{1'b0}};
          phase_diff[0] <=  polar_phase_denorm_in;                  // Phase difference for the new calc_ph[0]
        end
	  end
    end
  end


 
  genvar i;
  for(i=0; i<= (iteration-1); i=i+1)
  begin
    always_comb
    begin
      // Shifted variables
      phase_diff_pipe[i] = polar_phase_denorm[i] - calc_ph[i];
    end
  end   

  for(i=0; i< (iteration-1); i=i+1)
  begin
    always_comb
    begin
      // Shifted variables
      calc_i_shifted[i]    = $signed(calc_i[i])  >>> i;
      calc_q_shifted[i]    = $signed(calc_q[i])  >>> i;
    end
  end   

// (Iteration 1,2)  
  for(i=0; i<=1; i=i+1)
  begin
    always_comb
    begin
	  polar_phase_denorm[i+1]  = polar_phase_denorm[i];
      mag_no_gain_pipe[i+1]    = mag_no_gain_pipe[i];

      if(phase_diff_pipe[i][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end

      phase_diff[i+1] 		   = polar_phase_denorm[i] - calc_ph[i+1];

    end
  end

// Pipeline Stage 2 (Iteration 3)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[3]     		 <= {OPW{1'b0}};
      calc_q[3]     		 <= {OPW{1'b0}};
      calc_ph[3]    		 <= {NORM_PHW{1'b0}};
	  phase_diff[3] 		 <= {NORM_PHW{1'b0}};
	  polar_phase_denorm[3]  <= {NORM_PHW{1'b0}};
      mag_no_gain_pipe[3]    <= {22{1'b0}};
	end
	else 
	begin
	  phase_diff[3]          <= polar_phase_denorm[2] - calc_ph[3];
      polar_phase_denorm[3]  <= polar_phase_denorm[2];
      mag_no_gain_pipe[3]    <= mag_no_gain_pipe[2];
	  
	  if(phase_diff[2][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[3]  <= calc_i[2] + calc_q_shifted[2];  

        calc_q[3]  <= calc_q[2] - calc_i_shifted[2]; 

        calc_ph[3] <=  calc_ph[2] - arctan(2);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[3]  <= calc_i[2] - calc_q_shifted[2];  

        calc_q[3]  <= calc_q[2] + calc_i_shifted[2]; 

        calc_ph[3] <= calc_ph[2] + arctan(2);
      end
	end
  end
	


// (Iteration 4,5)
  for(i=3; i<=4; i=i+1)
  begin
    always_comb
    begin
      polar_phase_denorm[i+1]  = polar_phase_denorm[i];
      mag_no_gain_pipe[i+1]    = mag_no_gain_pipe[i];
	  
      if(phase_diff_pipe[i][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end
      phase_diff[i+1]          = polar_phase_denorm[i] - calc_ph[i+1];
    end
  end


// Pipeline Stage 3 (Iteration 6)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[6]     		 <= {OPW{1'b0}};
      calc_q[6]     		 <= {OPW{1'b0}};
      calc_ph[6]    		 <= {NORM_PHW{1'b0}};
	  phase_diff[6] 		 <= {NORM_PHW{1'b0}};
      polar_phase_denorm[6]  <= {NORM_PHW{1'b0}};
      mag_no_gain_pipe[6]    <= {22{1'b0}};
	end
	else 
	begin
	  phase_diff[6]          <= polar_phase_denorm[5] - calc_ph[6];
      polar_phase_denorm[6]  <= polar_phase_denorm[5];
      mag_no_gain_pipe[6]    <= mag_no_gain_pipe[5];
	  
	  if(phase_diff[5][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[6]  <= calc_i[5] + calc_q_shifted[5];  

        calc_q[6]  <= calc_q[5] - calc_i_shifted[5]; 

        calc_ph[6] <=  calc_ph[5] - arctan(5);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[6]  <= calc_i[5] - calc_q_shifted[5];  

        calc_q[6]  <= calc_q[5] + calc_i_shifted[5]; 

        calc_ph[6] <= calc_ph[5] + arctan(5);
      end
	end
  end

// (Iteration 7,8)
  for(i=6; i<=7; i=i+1)
  begin
    always_comb
    begin
      polar_phase_denorm[i+1]  = polar_phase_denorm[i];
      mag_no_gain_pipe[i+1]    = mag_no_gain_pipe[i];
	  
      if(phase_diff_pipe[i][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[i+1]  = calc_i[i] + calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] - calc_i_shifted[i]; 

        calc_ph[i+1] =  calc_ph[i] - arctan(i);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[i+1]  = calc_i[i] - calc_q_shifted[i];  

        calc_q[i+1]  = calc_q[i] + calc_i_shifted[i]; 

        calc_ph[i+1] = calc_ph[i] + arctan(i);
      end
      phase_diff[i+1]          = polar_phase_denorm[i] - calc_ph[i+1];
    end
  end

// Pipeline Stage 4 (Iteration 9)
always @(posedge clock or negedge rstb)
  begin
    if(~rstb ) 
    begin
      calc_i[9]     		 <= {OPW{1'b0}};
      calc_q[9]     		 <= {OPW{1'b0}};
      calc_ph[9]    		 <= {NORM_PHW{1'b0}};
	  phase_diff[9] 		 <= {NORM_PHW{1'b0}};
      polar_phase_denorm[9]  <= {NORM_PHW{1'b0}};
      mag_no_gain_pipe[9]    <= {22{1'b0}};
	end
	else 
	begin
	  phase_diff[9]          <= polar_phase_denorm[8] - calc_ph[9];
      polar_phase_denorm[9]  <= polar_phase_denorm[8];
      mag_no_gain_pipe[9]    <= mag_no_gain_pipe[8];
	  
	  if(phase_diff[8][NORM_PHW-1]) // If Phase difference from previous iteration is negative
      begin
		// Multiplication with 1-jk -> rotation by -arctan(k)
        calc_i[9]  <= calc_i[8] + calc_q_shifted[8];  

        calc_q[9]  <= calc_q[8] - calc_i_shifted[8]; 

        calc_ph[9] <=  calc_ph[8] - arctan(8);
      end
      else // If Phase difference from previous iteration is positive
      begin
        // Multiplication with 1+jk -> rotation by arctan(k)
        calc_i[9]  <= calc_i[8] - calc_q_shifted[8];  

        calc_q[9]  <= calc_q[8] + calc_i_shifted[8]; 

        calc_ph[9] <= calc_ph[8] + arctan(8);
      end
	end
  end


  function automatic [NORM_PHW-1 : 0] arctan;
  input [3:0] i;
  case(i)
  // 11 bit arctan values sufficient
  // Note : the given values are in Radians
  //These values are cumulatively accumulated to the NORM_PHW bitwide calc_ph, so function gives NORM_PHW bit result
  //											   // Radians      = 11 bit representation
  4'd0:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd1608}; // 0.785398163  = 11'h0648 
  4'd1:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd950};  // 0.463647609  = 11'h03B6
  4'd2:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd502};  // 0.244978663  = 11'h01F6
  4'd3:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd255};  // 0.124354995  = 11'h00FF
  4'd4:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd128};  // 0.06241881   = 11'h0080
  4'd5:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd64};   // 0.031239833  = 11'h0040
  4'd6:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd32};   // 0.015623729  = 11'h0020
  4'd7:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd16};   // 0.007812341  = 11'h0010
  4'd8:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd8};    // 0.00390623   = 11'h0008
  4'd9:  arctan = {{(NORM_PHW-11){1'b0}}, 11'd4};    // 0.001953123  = 11'h0004
  4'd10: arctan = {{(NORM_PHW-11){1'b0}}, 11'd2};    // 0.000976562  = 11'h0002
  default: arctan = {{(NORM_PHW-11){1'b0}}, 11'd0};                  
  endcase
  endfunction

endmodule
