# -*- coding: utf-8 -*-
"""
Created on Thu Jan  3 17:47:00 2019

@author: Ranjithkumar
"""

import numpy as np
import scipy.signal as sp
#import matplotlib.pyplot as plt

def dfe_filter_model(xn_i_in,xn_q_in,dc_sub_const,iq_corr_const,iq_corr_bypass,f4c_set,bypass,scale_factor,pad_zero,adc_capt_inv_data_launch,pattern_en):
  by12_taps = np.array([    1,     4,    15,    39,    88,   177,   324,   556,   904,  1406,  2109,  3068,
                         4342,  5992,  8078, 10653, 13761, 17433, 21686, 26514, 31891, 37763, 44045, 50618,
                         57340, 64044, 70555,76689, 82266, 87112, 91070, 94006, 95814, 96425, 95814, 94006,
                         91070, 87112, 82266,76689, 70555, 64044, 57340, 50618, 44045,37763, 31891, 26514,
                         21686, 17433, 13761,10653,  8078,  5992,  4342,  3068,  2109,  1406,   904,   556,
                         324,   177,      88,   39,    15,    4,   1])
  
  f1_by2_taps = np.array([1, 4, 6, 4, 1])
  
  f2_by2_taps = np.array([1,6,15,20,15,6,1])
  
  f3_by2_taps= np.array([    0,    52,     0,  -383,     0,  1560,     0, -4941,     0,
         20096, 32767, 20096,     0, -4941,     0,  1560,     0,  -383,
             0,    52,     0])
  
  f4r_by2_taps = np.array([    18,    199,    768,   1493,   1355,   -265,  -1857,   -982,
           1708,   2093,  -1193,  -3114,    359,   4072,    834,  -4968,
          -2488,   5788,   4801,  -6508,  -8196,   7101,  13786,  -7544,
         -25702,   7818,  81344, 120707,  81344,   7818, -25702,  -7544,
          13786,   7101,  -8196,  -6508,   4801,   5788,  -2488,  -4968,
            834,   4072,    359,  -3114,  -1193,   2093,   1708,   -982,
          -1857,   -265,   1355,   1493,    768,    199,     18])
      
  f4c_by2_taps_real_pos = np.array([    18,     31,   -731,   -672,   1101,   -186,   1104,    871,
            546,   2063,     17,   3083,   -105,   3661,    476,   3587,
           1979,   2751,   4527,   1190,   8192,   -902,  13237,  -3204,
          21295,  -5329,  50201, 105379, -28181,  -7665,  -1091,  -7496,
           3662,  -6470,   4493,  -4824,   3735,  -2894,   2322,  -1047,
            832,    403,   -348,   1242,  -1007,   1383,  -1091,    844,
           -692,   -258,    -96,  -1487,   -183,    183,      9])
      
  f4c_by2_taps_imag_pos = np.array([     0,    196,    235,  -1333,   -790,   -188,  -1493,    455,
          -1618,    354,  -1192,   -439,   -344,  -1781,    684,  -3438,
           1508,  -5093,   1599,  -6398,    232,  -7043,  -3850,  -6830,
         -14393,  -5720, -64005,  58868,  76306,  -1539,  25679,    852,
          13290,   2925,   6854,   4368,   3016,   5013,    895,   4857,
             47,   4052,     91,   2855,    640,   1571,   1313,    503,
           1723,    -59,   1351,    127,    -746,    -77,     15])  
  
  f4c_by2_taps_real_neg = np.array([    18,     31,   -731,   -672,   1101,   -186,   1104,    871,
            546,   2063,     17,   3083,   -105,   3661,    476,   3587,
           1979,   2751,   4527,   1190,   8192,   -902,  13237,  -3204,
          21295,  -5329,  50201, 105379, -28181,  -7665,  -1091,  -7496,
           3662,  -6470,   4493,  -4824,   3735,  -2894,   2322,  -1047,
            832,    403,   -348,   1242,  -1007,   1383,  -1091,    844,
           -692,   -258,    -96,  -1487,   -183,    183,      9]);
      
  f4c_by2_taps_imag_neg = np.array([     0,   -196,    -235,  1333,   790,   188,  1493,    -455,
           1618,   -354,   1192,    439,    344,   1781,   -684,   3438,
          -1508,   5093,  -1599,   6398,   -232,   7043,   3850,   6830,
          14393,   5720,  64005, -58868, -76306,   1539, -25679,   -852,
         -13290,  -2925,  -6854,  -4368,  -3016,  -5013,   -895,  -4857,
            -47,  -4052,    -91,  -2855,   -640,  -1571,  -1313,   -503,
          -1723,     59,  -1351,   -127,    746,     77,    -15] );  
  
  if(f4c_set==0):
    f4c_by2_taps_real = f4c_by2_taps_real_pos
    f4c_by2_taps_imag = f4c_by2_taps_imag_pos
  else:
    f4c_by2_taps_real = f4c_by2_taps_real_neg
    f4c_by2_taps_imag = f4c_by2_taps_imag_neg

   
  con_type = 'full'
  
  f1_bypass = bypass[0]
  f2_bypass = bypass[1]
  f3_bypass = bypass[2]
  f4_bypass = bypass[3]

  f0_scale  = scale_factor[0]
  f1_scale  = scale_factor[1]
  f2_scale  = scale_factor[2]
  f3_scale  = scale_factor[3]
  f4r_scale = scale_factor[4]
  f4c_scale = scale_factor[5]
  
  dc_sub_const_real = dc_sub_const[0]
  dc_sub_const_imag = dc_sub_const[1]
  
  mult_const_real  =  iq_corr_const[0]
  mult_const_imag1 =  iq_corr_const[1]
  mult_const_imag2 =  iq_corr_const[2]
  
  I = 16
  F = 0
  S = 1
  ZERO = np.array([0])
  if(pattern_en==0):
    if(adc_capt_inv_data_launch==0):
      filter_in_dly = 12 + 6 
      #filter_in_dly = 53
      #filter_in_dly = 52 
    else:
      filter_in_dly = 12
      #filter_in_dly = 46
  else:
    filter_in_dly = 0


  yn_by12_i_t=np.convolve(xn_i_in[filter_in_dly:],by12_taps,con_type)
  yn_by12_i = yn_by12_i_t[11::12]
  yn_by12_i_scaled = yn_by12_i/(2**f0_scale)
  yn_by12_i_out =  np.real(quantize_int(yn_by12_i_scaled,I,F,S))
  yn_by12_i_out = yn_by12_i_out.astype(np.int64)

  
  yn_by12_q_t=np.convolve(xn_q_in[filter_in_dly:],by12_taps,con_type)
  yn_by12_q = yn_by12_q_t[11::12]
  yn_by12_q_scaled = yn_by12_q/(2**f0_scale)
  yn_by12_q_out = np.real(quantize_int(yn_by12_q_scaled,I,F,S))
  yn_by12_q_out = yn_by12_q_out.astype(np.int64)
  
  dc_sub_real_tmp = yn_by12_i_out - dc_sub_const_real
  dc_sub_imag_tmp = yn_by12_q_out - dc_sub_const_imag 
  
  dc_sub_real_out = np.real(quantize_int(dc_sub_real_tmp,I,F,S))
  dc_sub_imag_out = np.real(quantize_int(dc_sub_imag_tmp,I,F,S))
  

  
  iq_corr_real_tmp = ((dc_sub_real_out*mult_const_real) + (dc_sub_imag_out * mult_const_imag1))
  iq_corr_imag_tmp = (dc_sub_imag_out * mult_const_imag2)
  iq_corr_real_tmp_scale = iq_corr_real_tmp /(2**(15))
  iq_corr_imag_tmp_scale = iq_corr_imag_tmp /(2**(15))
  
  if(iq_corr_bypass==0):
    f1_by2_i_in = np.real(quantize_int(iq_corr_real_tmp_scale,I,F,S))
    f1_by2_q_in = np.real(quantize_int(iq_corr_imag_tmp_scale,I,F,S))
  else:
    f1_by2_i_in =  np.real(dc_sub_real_out)
    f1_by2_q_in =  np.real(dc_sub_imag_out)
  
  
  if(pad_zero[0]):
    f1_by2_i_in = np.hstack((ZERO,f1_by2_i_in))
    f1_by2_q_in = np.hstack((ZERO,f1_by2_q_in))
      
  
  yn_f1_by2_i_t =np.convolve(f1_by2_i_in,f1_by2_taps,con_type)
  yn_f1_by2_i = yn_f1_by2_i_t[0::2]
  yn_f1_by2_i_scaled = yn_f1_by2_i/(2**f1_scale)
  f2_by2_i_in = np.real(quantize_int(yn_f1_by2_i_scaled,I,F,S))
  f2_by2_i_in = f2_by2_i_in.astype(np.int64)
  
  yn_f1_by2_q_t=np.convolve(f1_by2_q_in,f1_by2_taps,con_type)
  yn_f1_by2_q = yn_f1_by2_q_t[0::2]
  yn_f1_by2_q_scaled = yn_f1_by2_q/(2**f1_scale)
  f2_by2_q_in = np.real(quantize_int(yn_f1_by2_q_scaled,I,F,S))
  f2_by2_q_in = f2_by2_q_in.astype(np.int64)
  
  if(f1_bypass==1):
      f2_by2_i_in = f1_by2_i_in
      f2_by2_q_in = f1_by2_q_in
  
  if(pad_zero[1]):
    f2_by2_i_in = np.hstack((ZERO,f2_by2_i_in)).astype(np.int64)
    f2_by2_q_in = np.hstack((ZERO,f2_by2_q_in)).astype(np.int64)
      
  yn_f2_by2_i_t =np.convolve(f2_by2_i_in,f2_by2_taps,con_type)
  yn_f2_by2_i = yn_f2_by2_i_t[1::2]
  yn_f2_by2_i_scaled = yn_f2_by2_i/(2**f2_scale)
  f3_by2_i_in = np.real(quantize_int(yn_f2_by2_i_scaled,I,F,S))
  f3_by2_i_in = f3_by2_i_in.astype(np.int64)
  
  yn_f2_by2_q_t=np.convolve(f2_by2_q_in,f2_by2_taps,con_type)
  yn_f2_by2_q = yn_f2_by2_q_t[1::2]
  yn_f2_by2_q_scaled = yn_f2_by2_q/(2**f2_scale)
  f3_by2_q_in = np.real(quantize_int(yn_f2_by2_q_scaled,I,F,S))
  f3_by2_q_in = f3_by2_q_in.astype(np.int64)
  
  if(f2_bypass==1):
    f3_by2_i_in = f2_by2_i_in
    f3_by2_q_in = f2_by2_q_in

  if(pad_zero[2]):
    f3_by2_i_in = np.hstack((ZERO,f3_by2_i_in)).astype(np.int64)
    f3_by2_q_in = np.hstack((ZERO,f3_by2_q_in)).astype(np.int64)
  
  yn_f3_by2_i_t =np.convolve(f3_by2_i_in,f3_by2_taps,con_type)
  yn_f3_by2_i = yn_f3_by2_i_t[0::2]
  yn_f3_by2_i_scaled = yn_f3_by2_i/(2**f3_scale)
  f4r_by2_i_in = np.real(quantize_int(yn_f3_by2_i_scaled,I,F,S))
  f4r_by2_i_in = f4r_by2_i_in.astype(np.int64)
  
  yn_f3_by2_q_t=np.convolve(f3_by2_q_in,f3_by2_taps,con_type)
  yn_f3_by2_q = yn_f3_by2_q_t[0::2]
  yn_f3_by2_q_scaled = yn_f3_by2_q/(2**f3_scale)
  f4r_by2_q_in = np.real(quantize_int(yn_f3_by2_q_scaled,I,F,S))
  f4r_by2_q_in = f4r_by2_q_in.astype(np.int64)
  
  if(f3_bypass==1):
      f4r_by2_i_in = f3_by2_i_in
      f4r_by2_q_in = f3_by2_q_in
  
  if(pad_zero[3]):
    f4r_by2_i_in = np.hstack((ZERO,f4r_by2_i_in))
    f4r_by2_q_in = np.hstack((ZERO,f4r_by2_q_in))
    
  yn_f4r_by2_i_t =np.convolve(f4r_by2_i_in,f4r_by2_taps,con_type)
  yn_f4r_by2_i = yn_f4r_by2_i_t[1::2]
  yn_f4r_by2_i_scaled = yn_f4r_by2_i/(2**f4r_scale)
  f4c_by2_i_in = np.real(quantize_int(yn_f4r_by2_i_scaled,I,F,S))
  f4c_by2_i_in = f4c_by2_i_in.astype(np.int64)
        
  
  yn_f4r_by2_q_t =np.convolve(f4r_by2_q_in,f4r_by2_taps,con_type)
  yn_f4r_by2_q = yn_f4r_by2_q_t[1::2]
  yn_f4r_by2_q_scaled = yn_f4r_by2_q/(2**f4r_scale)
  f4c_by2_q_in = np.real(quantize_int(yn_f4r_by2_q_scaled,I,F,S))
  f4c_by2_q_in = f4c_by2_q_in.astype(np.int64)
  
  if(pad_zero[4]):
    f4c_by2_i_in = np.hstack((ZERO,f4c_by2_i_in))
    f4c_by2_q_in = np.hstack((ZERO,f4c_by2_q_in))
  
  yn_f4cr_by2_i_t =np.convolve(f4c_by2_i_in,f4c_by2_taps_real,con_type)
  yn_f4cr_by2_i = yn_f4cr_by2_i_t[1::2]
  
  
  yn_f4cr_by2_q_t =np.convolve(f4c_by2_q_in,f4c_by2_taps_real,con_type)
  yn_f4cr_by2_q = yn_f4cr_by2_q_t[1::2]
  
  
  yn_f4ci_by2_i_t =np.convolve(f4c_by2_i_in,f4c_by2_taps_imag,con_type)
  yn_f4ci_by2_i = yn_f4ci_by2_i_t[1::2]
  
  
  yn_f4ci_by2_q_t =np.convolve(f4c_by2_q_in,f4c_by2_taps_imag,con_type)
  yn_f4ci_by2_q = yn_f4ci_by2_q_t[1::2]
  
  f4c_by2_i_out_t = yn_f4cr_by2_i - yn_f4ci_by2_q
  f4c_by2_q_out_t = yn_f4ci_by2_i + yn_f4cr_by2_q
  
  f4c_by2_i_out_scaled = f4c_by2_i_out_t/(2**f4c_scale)
  f4c_by2_i_out = np.real(quantize_int(f4c_by2_i_out_scaled,I,F,S))
  f4c_by2_i_out = f4c_by2_i_out.astype(np.int64)
  
  f4c_by2_q_out_scaled = f4c_by2_q_out_t/(2**f4c_scale)
  f4c_by2_q_out = np.real(quantize_int(f4c_by2_q_out_scaled,I,F,S))
  f4c_by2_q_out = f4c_by2_q_out.astype(np.int64)
  
  yn_cmplx_by2_t=np.convolve(f4c_by2_i_in +1j*f4c_by2_q_in,f4c_by2_taps_real +1j*f4c_by2_taps_imag,con_type)
  yn_cmplx_by2  = yn_cmplx_by2_t[1::2]
  
  if(f4_bypass==1):
      fir_i_out = f4c_by2_i_out
      fir_q_out = f4c_by2_q_out
  else:
      fir_i_out = f4c_by2_i_in
      fir_q_out = f4c_by2_q_in   
  yn_out =  fir_i_out + 1j*fir_q_out
  
  #plt.subplot(6,1,1)
  #plt.plot(f1_by2_i_in)
  #plt.title('F1 by2 in')
  #plt.subplot(6,1,2)
  #plt.plot(f2_by2_i_in)
  #plt.title('F2 by2 in')
  #plt.subplot(6,1,3)
  #plt.plot(f3_by2_i_in)
  #plt.title('F3 by2 in')
  #plt.subplot(6,1,4)
  #plt.plot(f4r_by2_i_in)
  #plt.title('F4r by2 in')
  #plt.subplot(6,1,5)
  #plt.plot(f4c_by2_i_in)
  #plt.title('F4c by2 in')
  #plt.subplot(6,1,6)
  #plt.plot(fir_i_out)
  #plt.title('ADC out')
  return [yn_out , xn_i_in,yn_by12_i_t,yn_by12_i,f1_by2_i_in,yn_f1_by2_i_t,yn_f1_by2_i,f2_by2_i_in,yn_f2_by2_i_t,yn_f2_by2_i,f3_by2_i_in,yn_f3_by2_i_t,yn_f3_by2_i,f4r_by2_i_in,yn_f4r_by2_i_t,yn_f4r_by2_i,f4c_by2_i_in,f4c_by2_q_in,f4c_by2_i_out_t,f4c_by2_i_out,f4c_by2_q_out_t,f4c_by2_q_out]

def quantize_int(x,I,F,S):
    '''
    Wrapper to quantize a real world value x to an integer representation
    of <I.F,S>
    '''

   
    
    # number of bits and clip values for asymetric quantizer
    bits = I+F-S
    peak = 2**(I-S)
    
    q = 2**bits
    
    #round off to nearest integer
    xreal = my_round(q*np.real(x)/peak)
    ximag = my_round(q*np.imag(x)/peak)
    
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
    
#def my_round(x):
#  y=x
#  for i in range(len(x)) :
#    y[i]=quantize_int(x[i]+0.5)
#  return y
def my_round(x):
  y=np.floor(x+0.5)
  return y
