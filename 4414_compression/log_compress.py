# -*- coding: utf-8 -*-
"""
Created on Wed Sep  4 11:51:56 2019

@author: Viji Kumar
Model that demonstrates the behaviour of the log2 compression module
"""

from __future__ import print_function
import numpy as np
import math
import matplotlib.pyplot as plt

INV_28 = 0x92 # 1/28 * 2^12 OBSOLETE

#NORM_FACTOR = 0x11B6D # 31/28 * 2^16

NORM_FACTOR = 0xE # (2**-28)-(2**-31) * 2^32
INV_CORDIC_GAIN = 0x9B75 # 1/1.64675607 * 2^16

#Number of input bits for LUT	6
lut_in_width = 7
#Shifter operating width	32+1
shifter_op_width = 32+1
#Shifter output width
shifter_out_width = lut_in_width
# Output bit width of LUT	3
lut_out_width = 3

#log2(2^29) = 29 represented with (lut_out_width) fractional bits to subtract from final log2 result
log2_2power29 = 0x1D


no_of_din = 0x80
start_value = 0 

log2_result = np.empty(start_value+no_of_din)
shifter_output  = np.empty(start_value+no_of_din, int)
log2_exp_mantissa  = np.empty(start_value+no_of_din, int)


def log_compress_fn(din):
    if(din==0):
        exponent = 0
        log2_exp_mantissa = 0
    else:
        #print("Magnitude 29bit with cordic gain= = 0x%x " % int(din))
        din_no_gain = np.floor((din * INV_CORDIC_GAIN) / (2**13)) # Taking 32 MSBs from result
        
        if(din_no_gain ==0):
            log2_exp_mantissa = 0
        else:
            #print ("Magnitude 32-bit without Cordic gain = 0x%x " % int(din_no_gain))
            
            din_normalize = int((int(din_no_gain)) - NORM_FACTOR) #Taking 32 bits without loss
            #print ("Normalized 32 bit Magnitude, new din = 0x%x " % int(din_normalize & 0x1FFFFFFFF))
            
            if(din_normalize <=0):
                log2_exp_mantissa = 0
            else:
                exponent = math.floor(math.log2(din_normalize)) #LUT in RTL
                #print ("log2 of exponent = ", hex(exponent))
                
#                norm_exponent = int((exponent * INV_28) / (2**7)) & 0x1F
#                print ("Normalized exponent = 0x%x"% ((norm_exponent)))
                
                shifter_output = int((int(din_normalize) << (shifter_op_width - exponent -1)) & 0xFFFFFFFF) >> (shifter_op_width - shifter_out_width-1)
#                print ("Barrel Shifter Out = ", hex(shifter_output))
               
                
                log2_mantissa = int(math.log2(1+(shifter_output/2**lut_in_width)) * (2**lut_out_width))
                #print ("log2 mantissa = 0x%x "% log2_mantissa)
        
                log2_exp_mantissa = (exponent*2**lut_out_width + log2_mantissa)
#                print ("log2 (normalised & final) result = 0x%x "% (log2_exp_mantissa))
                 
                log2_result = ((exponent*2**lut_out_width + log2_mantissa) - (log2_2power29 << lut_out_width)) / (2**lut_out_width)
#                print ("Checking only : log2 result value to match with actual value = ",log2_result)
            
#                print ("=================================================================")
    return int(log2_exp_mantissa)
    
