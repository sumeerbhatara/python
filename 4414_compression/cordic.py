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
PI = 0x1922     # pi * 2^11 with 11 fractional bits
INV_PI = 0x28B  #(1/PI)*2^11

BITS_FOR_ARCTAN = 11
BITS_IP = 32
BITS_MAG = 29
BITS_PH = 8
BITS_NORM_PH = 22 #Operating bit width chosen based on max possible cumulative value
iterations = 10

def cordic_fn(real_Part, img_Part):
    I = np.longlong(real_Part) # * 2**BITS_IP)
    Q = np.longlong(img_Part)  #  * 2**BITS_IP)
    
    in_array = [1, 0.500000, 0.250000, 0.125000, 0.062500, 0.031250, 0.015625, 0.007813, 0.003906, 0.001953] 
        
    #Creating the LUT for the arctan values
    # Expressing the arctan values with 11 bits
    arctan_Values = np.round(np.arctan(in_array) * (2**BITS_FOR_ARCTAN))
        
       
    def get_i_and_q(I, Q, l):
        global acc_phase_rads
     #ONE TIME#############################
        if(l == -1):
#            print ("Original I = 0x%x" % (int(I) & 0xffffffff))
#            print ("Original Q = 0x%x" % (int(Q) & 0xffffffff))
            acc_phase_rads = 0.0
            if Q >= 0:
                tmp_I = I
                I = Q		# subtract 90 degrees
                Q = -tmp_I
                acc_phase_rads = HALF_PI
                #print("new I, Q", I, Q)
            else:
                tmp_I = I
                I = -Q		#  add 90 degrees
                Q = tmp_I
                acc_phase_rads = -HALF_PI
          #ONE TIME#############################
        else:      
            phase_rads = int(arctan_Values[l]) 
            if (Q >= 0):
#                print ("Entered positive" )
            # phase is positive: do negative rotation : Multiplication with 1-jk -> rotation by -arctan(k)
                tmp_I = I
                I = I + np.floor(Q * 2**-l)
                Q = Q - np.floor(tmp_I * 2**-l)
                acc_phase_rads += phase_rads
            else:
#               print ("Entered negative" )
           # phase is negative: do positive rotation : Multiplication with 1+jk -> rotation by arctan(k)
               tmp_I = I
               I = I - np.floor(Q * 2**-l)
               Q = Q + np.floor(tmp_I * 2**-l)
               acc_phase_rads -= phase_rads
#        print ("Cumulative Phase= 0x%x "% ((int(acc_phase_rads) & 0x3fff)))     
        return acc_phase_rads, I, Q
    
    
    
    for l in range(-1, iterations-1):
    
        phase, I, Q = get_i_and_q(I, Q, l)
#        print ("I Q value= 0x%x  0x%x"% ((int(I) & 0xffffffff), (int(Q) & 0xffffffff)))
#        print ("I Q value= ", (I), (Q) )
        magnitude = np.floor(I / (2**3))
#        print ("Mag value= ", magnitude )
    
    #Code snippet to test saturation
#    phase = np.round(-np.pi * 0.9* (2**11))
#    print ("Dummy Phase (saturated)= 0x%x "% ((int(phase) & 0xFfff)))
    
    if(phase >= np.round(np.pi * (2**11))): #Checking with phase > 0x1922 (PI*2^11)
        phase = np.round(np.pi * 1.0* (2**11))
    elif(phase < np.round(-np.pi * (2**11))):  #Checking with phase < 0xE6DF (-PI*2^11)
        phase = np.round(-np.pi * 1.0* (2**11))
    
#    print ("Saturated Phase with 14 significant bits (MSB sign), FD 11= 0x%x "% ((int(phase) & 0xFFFF)))

    # Normalising Cumulative Phase 
    # Normalised value = (calc_ph + (pi*2^11) / 2 ) * (INV_PI * 2^11)
    # Finally considering only 8 bits of 22 bits
    norm_phase = np.floor( np.floor((phase + PI)/2 ) * (INV_PI) / (2**(BITS_NORM_PH - BITS_PH)))
        
        
#    print ("Final I = 0x%x" % (int(I) & 0xffffffff))
#    print ("Final Q = 0x%x" % (int(Q) & 0xffffffff))
#    print ("Phase with 14 significant bits (MSB Sign bit) = 0x%x" % (int(phase) & 0x3fff))
    
#    print ("*****************************************************************")
#    print ("Magnitude with %d bits (With Cordic gain) = 0x%x " % (BITS_MAG, int(magnitude) & 0x3fffffff))
#    print ("Phase with %d bits = 0x%x" % (BITS_PH, int(norm_phase) & 0xff))
#    print ("=================================================================")
    return int(magnitude), (int(norm_phase))