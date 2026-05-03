# -*- coding: utf-8 -*-
"""
Created on Wed Aug 29 22:23:22 2018

@author: Sachin Bharadwaj
@Commets: This is a fixed point library for quantization purposes
"""
import numpy as  np

def quantize_asym_int(x,I,F,S):
    '''
    Wrapper to quantize a real world value x to an integer representation
    of <I.F,S>
    '''
    
    # number of bits and clip values for asymetric quantizer
    bits = I+F-S
    peak = 2**(I-S)
    
    q = 2**bits
    
    #round off to nearest integer
    xreal = np.round(q*np.real(x)/peak)
    ximag = np.round(q*np.imag(x)/peak)
    
    #clip real part
    xreal[xreal > (q-1)] = q-1
    if S:
        xreal[xreal < -q] = -q
    else:
        xreal[xreal < -q] = 0
        
    # clip imag part
    ximag[ximag > (q-1)] = q-1
    if S:
        ximag[ximag < -q] = -q
    else:
        ximag[ximag < -q] = 0
        
    return xreal+1j*ximag
    
    