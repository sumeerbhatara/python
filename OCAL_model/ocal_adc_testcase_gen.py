# -*- coding: utf-8 -*-
"""
Created on Fri Aug 27 15:17:51 2021

@author: ranjith
"""


import matplotlib.pyplot as plt
import numpy as np
import dac_model as dac
import adc_model as adc

# Start of main program

# Define variables
def ocal_adc_testcase_gen(dfe_mode):
    n = 4096  # Number of samples
    t = np.arange(n)  # Generate samples from 0 to n-1
    signal_bin = 8
    fm = signal_bin / n  # Signal frequency
    imag_offset = int((n/signal_bin)) - int((n/signal_bin)/4)
    vm = 0.5  # Signal amplitude
    vdc = 0.0
    #u_noise = 10**(-10.0/20) * vm * ((np.random.rand(n)) - 0.5)
    u_noise = 0
    v = vdc + vm*np.sin(2*np.pi*fm*t) + u_noise  # Signal time samples
    #u_noise = 10**(-10.0/20) * vm * ((randx/N) - 0.5)
    inbits = 14  # input bit width
    osr = 132  # 10MHz BW at 450MHz input
    bin_spread = 4
    signal_bin_start = signal_bin - int(bin_spread/2)
    signal_bin_end   = signal_bin + int(bin_spread/2)
    noise_bin_start = signal_bin_end + 1
    noise_bin_end   = 511   
    
    
    # Quantize input to 14 bits
    vq = np.zeros_like(v)  # Initialize quantized version of input
    for i in t:
        vq[i] = dac.quantizer(v[i], 2**inbits, 1)
    
    DAC_PATTERN = open("dac_pattern.txt", "w")
    for i in t:
        DAC_PATTERN.write("%d\n"%(vq[i]*(2**inbits)))
    
    vq_extend = vq.copy()
    if(dfe_mode==1):
        ext_limit = 4 * 4
    elif(dfe_mode==2):
        ext_limit = 4 * 2
    else:
        ext_limit = 4 
    for i in range(ext_limit):
        vq_extend = np.hstack([vq,vq_extend])
        
    dac_in_i = vq_extend
    dac_in_q = vq_extend[imag_offset:]
    
    dac_out_i = dac.dac_model(dac_in_i)
    dac_out_q = dac.dac_model(dac_in_q)
    
    dfilt_i = np.convolve(dac_out_i, np.ones(16))/16
    dfilt_q = np.convolve(dac_out_q, np.ones(16))/16
    ui_2p7G_Fs = dfilt_i[15:16+np.size(dfilt_i)]
    uq_2p7G_Fs = dfilt_q[15:16+np.size(dfilt_q)]
    
    ui_5p4G_Fs = np.repeat(ui_2p7G_Fs, 2)
    uq_5p4G_Fs = np.repeat(uq_2p7G_Fs, 2)
    
    adc_data_i = adc.adc_model(ui_5p4G_Fs)
    adc_data_q = adc.adc_model(uq_5p4G_Fs)
    
    return([adc_data_i,adc_data_q,imag_offset,signal_bin_start,signal_bin_end,noise_bin_start,noise_bin_end,dac_in_i,dac_in_q])
