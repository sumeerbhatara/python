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

VAL_28 = 0x1C000 #28 * 2^12
#DENORM_FACTOR = 0xE739  #28/31 * 2^12

DENORM_FACTOR = 0xE # (2**-28)-(2**-31) * 2^32

# Output bit width of LUT
lut_out_width = 3



def antilog_fn(din_antilog):
#    Denormalising the 8 bit input
    # Select upper 5 bits
    shift_count = (din_antilog >> lut_out_width)
    #print("shift_count = 0x%x" % (shift_count & 0xFFFFF))
    
    # Getting 3 bit mantissa
    mantissa = din_antilog & 0x07
    #print("mantissa bits = %d" % mantissa)
    
    lut_result = antilog_lut(mantissa) #32 bit values for adding DENORM FACTOR
    #print("lut result = 0x%x" % lut_result)
        
    #This magnitude rounding (based on feedback of magnitude to log2 and comparing output) is to be implemented in RTL

    magnitude_29bit = ((((0x1_0000_0000 + lut_result) << shift_count) >> 32) + DENORM_FACTOR)>> 3
    #print("Antilog2 = 0x%x" % (magnitude_29bit & 0x1FFFFFFF))
    
##    For checking the LUT values
#    for i in range(0, 8):
#        print("lut values %d = %x" % (i, antilog_lut(i)) )

#    print ("=================================================================")
    return magnitude_29bit

    # LUT for Mantissa
def antilog_lut(mantissa):
    
    antilog_lut_value = int(np.round(( (2**(mantissa/8)) - 1) * (2**32)))
#    print("lut values %f " % ( (2**(mantissa/8)) - 1) )

    return antilog_lut_value   
    
