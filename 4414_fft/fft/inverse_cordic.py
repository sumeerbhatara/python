# -*- coding: utf-8 -*-
"""
Created on Wed Dec  21 11:51:56 2019

@author: Viji Kumar
Model that demonstrates the behaviour of the rectangular to polar conversion using cordic
"""
from __future__ import print_function
import numpy as np
import math
import matplotlib.pyplot as plt

HALF_PI = 0xC91 #1.570796 * 2^11 with 11 fractional bits
#PI = 0x1922     # pi * 2^11 with 11 fractional bits
PI_VALUE = 0x3243F #PI *2^16 with 16 fractional bits
INV_PI = 0x28B  #(1/PI)*2^11
DENORM_CONST = 0x64E # (2*PI)/255 *2^16 
INV_CORDIC_GAIN = 0x9B75 # 1/1.64675607 * 2^16


FD = 16 # Number of fractional digits in the I and Q values 
BITS_FOR_ARCTAN = 11
BITS_OP = 32
BITS_MAG = 29
BITS_PH = 8
BITS_NORM_PH = 22 #Operating bit width chosen based on max possible cumulative value
iterations = 10

def inv_cordic_fn(magnitude, phase):
#    print ("Magnitude = 0x%x" % (int(magnitude) & 0xffffffff))
    denorm_phase = ((phase * DENORM_CONST) - PI_VALUE) >> 5
       
    in_array = [1, 0.500000, 0.250000, 0.125000, 0.062500, 0.031250, 0.015625, 0.007813, 0.003906, 0.001953] 
        
    #Creating the LUT for the arctan values
    # Expressing the arctan values with 11 bits
    arctan_Values = np.round(np.arctan(in_array) * (2**BITS_FOR_ARCTAN))
        
       
    def get_i_and_q_from_phase(denorm_phase, l):
        global acc_phase_rads, phase_diff, I, Q
     #ONE TIME#############################
        if(l == -1):
            #print ("denorm Phase = 0x%x" % (int(denorm_phase) & 0xffffff))
            acc_phase_rads = 0
            if denorm_phase > HALF_PI:      # Phase > 90 => Start C = 0 + j1
                I = 0x0
                Q = 1 << FD
                acc_phase_rads = HALF_PI
                phase_diff = denorm_phase - HALF_PI
                #print("new I, Q", I, Q)
            else:
                if denorm_phase < -HALF_PI: # Phase < -90 => Start C = 0 - j1
                    I = 0x0
                    Q = -1 << FD
                    acc_phase_rads = -HALF_PI
                    phase_diff = denorm_phase - (-HALF_PI)
                else:
                    I = 1 << FD         #Else => Start C = 1+ j0
                    Q = 0x0
                    acc_phase_rads = 0
                    phase_diff = denorm_phase
          #ONE TIME#############################
        else:      
            phase_rads = int(arctan_Values[l]) 
            if (phase_diff >= 0):
#                print ("Entered positive" )
            # phase is positive: do negative rotation : Multiplication with 1+jk -> rotation by arctan(k)
                tmp_I = I
                I = I - (Q >> l)
                Q = Q + (tmp_I >> l)
                acc_phase_rads += phase_rads
            else:
#               print ("Entered negative" )
           # phase is negative: do positive rotation : Multiplication with 1-jk -> rotation by -arctan(k)
               tmp_I = int(I)
               I = I + (Q >> l)
               Q = Q - (tmp_I >> l)
               acc_phase_rads -= phase_rads
               
            phase_diff =  denorm_phase - acc_phase_rads
#        print ("diff. Phase = 0x%x  Accum. Phase = 0x%x" % ((int(phase_diff) & 0xffffff), (int(acc_phase_rads) & 0xffffff)))
#        print ("" % )
        return I, Q
    
    
    
    for l in range(-1, iterations-1):
    
        cos_val, sin_val = get_i_and_q_from_phase(denorm_phase, l)
#    print ("I Q value= 0x%x  0x%x"% ((int(cos_val) & 0xffffffff), (int(sin_val) & 0xffffffff)))
        
    # Removing Cordic gain from the intermediate result
    remove_cordic_gain = (magnitude * INV_CORDIC_GAIN) >> 13 #Getting 32 significant digits from 45 bit result
    #print("remove_cordic_gain 0x%x"% remove_cordic_gain)
    
#    print ("COSINE = 0x%x" % (cos_val & 0xffffffff))
#    print ("SINE = 0x%x" % (sin_val & 0xffffffff))
    
    #Final calculation of Real and Imaginary parts of the new complex number
    Real_Part = (cos_val * remove_cordic_gain) >> 16
    Img_Part  = (sin_val * remove_cordic_gain) >> 16
        
    
#    print ("*****************************************************************")
#    print ("Complex number I = 0x%x with %d bits" % (Real_Part & 0xffffffff, BITS_OP))
#    print ("Complex number Q = 0x%x with %d bits" % (Img_Part  & 0xffffffff, BITS_OP))
#    print ("=================================================================")
    
    return int(Real_Part), int(Img_Part)
