#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Dec 14 16:43:58 2018

@author: ranjith
"""
import numpy as np
import os
import matplotlib.pyplot as plt
import dfe_filter_chain as fm
import fft_filter as ft
import compress_8bit
import fft_settings
import itertools
import ocal_adc_testcase_gen as ocal_tc
import sys

MODEL_PATH=os.popen("echo $MODEL_PATH").readlines()
MODEL_PATH=MODEL_PATH[0].strip()
print (MODEL_PATH)
MODEL_PATH = "."


def bitget(num,idx):
    return int((num & (1<<idx))!=0 )

def sign_extension(num,pos,width):
  if(bitget(num,pos)):
    op = num | (((2**width)-1)<<(pos+1))
  else:
    op = num
  return op 

def rev_hex_str(str_val):
  rev_str = ("%s%s%s%s%s%s%s%s"%(str_val[14:16],str_val[12:14],str_val[10:12],str_val[8:10],str_val[6:8],str_val[4:6],str_val[2:4],str_val[0:2]))
  return rev_str



fft_settings.init()
gen_Testcase       = fft_settings.glb_gen_Testcase
FFT_SIZE           = fft_settings.glb_FFT_SIZE
fft0_start_idx     = fft_settings.glb_fft0_start_idx
fft1_start_idx     = fft_settings.glb_fft1_start_idx
fft2_start_idx     = fft_settings.glb_fft2_start_idx
fft3_start_idx     = fft_settings.glb_fft3_start_idx
Numsamp            = fft_settings.glb_Numsamp
coeff_scale        = fft_settings.glb_coeff_scale
compression_scale0 = fft_settings.glb_compression_scale0
compression_scale1 = fft_settings.glb_compression_scale1
compression_scale2 = fft_settings.glb_compression_scale2
compression_scale3 = fft_settings.glb_compression_scale3
input_resolution   = fft_settings.glb_input_resolution
output_resolution  = fft_settings.glb_output_resolution 
twiddle_resolution = fft_settings.glb_twiddle_resolution
window_resolution  = fft_settings.glb_window_resolution
fft_type           = fft_settings.glb_fft_type
signal_resolution  = fft_settings.glb_signal_resolution
random_input       = fft_settings.glb_random_input
no_of_chirps       = fft_settings.glb_chirps
iq_corr_bypass     = fft_settings.glb_iq_corr_bypass
iq_swap_en         = fft_settings.glb_iq_swap_en
dfe_mode           = fft_settings.glb_dfe_mode
filter_tc_depth    = fft_settings.glb_filter_tc_depth
f4c_coeff_set      = fft_settings.glb_f4c_coeff_set
adc0_dc_sub_const  = fft_settings.glb_adc0_dc_sub_const
adc1_dc_sub_const  = fft_settings.glb_adc1_dc_sub_const
adc2_dc_sub_const  = fft_settings.glb_adc2_dc_sub_const
adc3_dc_sub_const  = fft_settings.glb_adc3_dc_sub_const
adc0_iq_corr_const = fft_settings.glb_adc0_iq_corr_const
adc1_iq_corr_const = fft_settings.glb_adc1_iq_corr_const
adc2_iq_corr_const = fft_settings.glb_adc2_iq_corr_const
adc3_iq_corr_const = fft_settings.glb_adc3_iq_corr_const
pattern_en         = fft_settings.glb_pattern_en
pattern_mode       = fft_settings.glb_pattern_mode
compress_mode      = fft_settings.glb_compress_mode
data_tx_mode       = fft_settings.glb_data_tx_mode
adc_capt_inv_data_launch = fft_settings.glb_adc_capt_inv_data_launch
adc_start_index    = 0
ocal_testcase_en   = fft_settings.glb_ocal_testcase_en
ocal_snr_calc      = fft_settings.glb_ocal_snr_calc

FOLDER_COMMON = ("fft_top")
FOLDER = ("fft_top")
FOLDER_DEBUG = ("fft_top")

dirName = "test_cases"
if not os.path.exists(dirName):
  os.mkdir(dirName)
dirName = "test_cases/fft_top"
if not os.path.exists(dirName):
  os.mkdir(dirName)

#Deleting old generated files
print("Deleting old generated files\n")
os.system("rm "+MODEL_PATH+"/fft/test_cases/fft_top/golden_*")

FD_FFT_COREIM1          = open((MODEL_PATH+"/fft/test_cases/%s/golden_coeff_reim_firstquarter_bin.txt"%(FOLDER_COMMON)), "w")
FD_FFT_COREIM2          = open((MODEL_PATH+"/fft/test_cases/%s/golden_coeff_reim_firstquarter_even_bin.txt"%(FOLDER_COMMON)), "w")
FILE_WINDOW_R           = open((MODEL_PATH+"/fft/test_cases/%s/golden_fft_window.txt"%(FOLDER_COMMON)), "w")

filter_tc_depth = fft_settings.glb_filter_tc_depth




if(pattern_en==1):
  pattern_file   = "adc_pattern_ram_hex.txt"
  with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(pattern_file)) as pat_file:
    pat_array = pat_file.readlines() 
  if(pattern_mode==0):
    mem_location = 1023 
    pat_xn     = np.random.randint(-1,1,int(mem_location*64/4)*2)
    pat_xn     = pat_xn.astype("str")
    pat_xn_i   = np.random.randint(-1,1,int(mem_location*64/4))
    pat_xn_q   = np.random.randint(-1,1,int(mem_location*64/4))
    for i in range(mem_location*4):
        bin_str = rev_hex_str(np.binary_repr(np.int16(int(pat_array[i][0:4],16)),16))
        for j in range(8):
            pat_xn[(i*8)+j] = bin_str[(j*2):(j*2)+2]
    m=0
    n=0
    for i in range(0,int(mem_location*64/4)*2,24):
      for j in range(12):
        if(pat_xn[i+j]=="11"):
          pat_xn_i[m] = -1
        elif(pat_xn[i+j]=="00"):
          pat_xn_i[m] = 0
        else:
          pat_xn_i[m] = 1
        m = m+1
      for j in range(12):
        if(pat_xn[i+j+12]=="11"):
          pat_xn_q[n] = -1
        elif(pat_xn[i+j+12]=="00"):
          pat_xn_q[n] = 0
        else:
          pat_xn_q[n] = 1
        n = n+1
  else:
    mem_location = 1024 
    pat_xn     = np.random.randint(-1,1,mem_location*4)
    fft_pattern_iq = np.random.randint(-1,1,mem_location*4*2)
    fft_pattern_iq = fft_pattern_iq.astype(complex)
    pat_xn     = pat_xn.astype("str")
    for i in range(mem_location*4):
       pat_xn[i] = np.int16(int(pat_array[i][0:4],16))
    pat_xn_i = pat_xn[0:(mem_location*4):2].astype(int)
    pat_xn_q = pat_xn[1:(mem_location*4):2].astype(int)
    pat_xn_i_double = np.hstack([pat_xn_i,pat_xn_i])
    pat_xn_q_double = np.hstack([pat_xn_q,pat_xn_q])
    fft_pattern_iq = pat_xn_i_double  + 1j*pat_xn_q_double

#DFE Mode Config
if(dfe_mode==1):
  bypass = [0,0,0,0]      
elif(dfe_mode==2):
  bypass = [1,0,0,0] 
elif(dfe_mode==3):
  bypass = [1,1,0,0] 
elif(dfe_mode==4):
  bypass = [1,1,1,1] 

filter_scale = [6,4,6,16,18,18]

##IQ Corr Quantizer
#I = 1
#F = input_resolution-I
#S = 1
#mult_const_r_qt_int  =  np.real((ft.quantize_int(iq_corr_const[0],I,F,S))).astype(int)
#mult_const_i1_qt_int =  np.real((ft.quantize_int(iq_corr_const[1],I,F,S))).astype(int)
#mult_const_i2_qt_int =  np.real((ft.quantize_int(iq_corr_const[2],I,F,S))).astype(int)
#
#
#print("Quatntized IQ CORR CONST")
#print(" REG 1 =%d \n REG 2 =%d \n REG 3 =%d \n"%(mult_const_r_qt_int,mult_const_i1_qt_int,mult_const_i2_qt_int))

#iq_corr_const_qt = [mult_const_r_qt_int,mult_const_i1_qt_int,mult_const_i2_qt_int]


#Delay Match for internal filter
#delay_match = [f1,f2,f3,f4r,f4c]
if(dfe_mode==3):
  delay_match = [0,0,0,0,0]
elif(dfe_mode==4):
  delay_match = [0,0,0,0,0]
elif(dfe_mode==2):
  delay_match = [0,0,0,0,0]
else:
  delay_match = [0,0,0,0,0]


#Window Quantize
blackman_w = np.blackman(FFT_SIZE)
I = 1
F = window_resolution-1
S = 1
blackman_w_qt = ft.quantize_int(blackman_w,I,F,S)/(2**F)
blackman_w_qt_int =  ft.quantize_int(blackman_w,I,F,S)

for j in range(len(blackman_w_qt_int[0:2048])):
  FILE_WINDOW_R.write("%s\n"%(np.binary_repr(int(np.real(blackman_w_qt_int[j])),window_resolution)[1:]))

#COEFF for FFT
coeff=[0 for i in range(4096)]
i = np.arange(0,4096,1)  
tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/4096) - 1j*np.sin(2*np.pi*i/4096))
I=1
F = twiddle_resolution-I
S=1
coeff1 = ft.quantize_int(tmp_coeff,I,F,S)  
coeff = coeff1

ft.capture_reim_testcase(FD_FFT_COREIM1  ,coeff[0:528],twiddle_resolution)
ft.capture_reim_testcase(FD_FFT_COREIM2  ,coeff[0:544:2],twiddle_resolution)



for ch_idx in [0,1,2,3]:
  chirp_pat_idx = 0
  FILE_FILTER_IN_REAL     = open((MODEL_PATH+'/fft/test_cases/%s/golden_ch%s_adc_i_timedomain_bin.txt'%(FOLDER,ch_idx)),"w")
  FILE_FILTER_IN_IMAG     = open((MODEL_PATH+'/fft/test_cases/%s/golden_ch%s_adc_q_timedomain_bin.txt'%(FOLDER,ch_idx)),"w")
  FILE_FILTER_OUT         = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_filter_out_hex.txt"%(FOLDER,ch_idx)), "w")
  FILE_FFT_BYPASS_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode0_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M0_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize0_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M1_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize1_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M1A_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize1A_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M1C_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize1C_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M2_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize2_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M3_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize3_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M2_NO_SE_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize2A_hex.txt"%(FOLDER,ch_idx)), "w")
  FFT_OUT_M3_NO_SE_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_fft_out_DataSize3A_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M0_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize0_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M1A_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize1A_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M1B_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize1B_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M1C_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize1C_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M2_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize2_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M3A_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize3A_hex.txt"%(FOLDER,ch_idx)), "w")
  DFC_OUT_M3B_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_dfc_out_TxMode1_DataSize3B_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M0_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize0_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M1A_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize1A_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M1B_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize1B_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M1C_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize1C_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M2_REIM_H       = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize2_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M3A_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize3A_hex.txt"%(FOLDER,ch_idx)), "w")
  CSI_OUT_M3B_REIM_H      = open((MODEL_PATH+"/fft/test_cases/%s/golden_ch%s_csi_out_TxMode1_DataSize3B_hex.txt"%(FOLDER,ch_idx)), "w")
   
  if(ocal_testcase_en==1):
      [xn_i_ocal,xn_q_ocal,ocal_pattern_offset,ocal_signal_start_bin,ocal_signal_end_bin,ocal_noise_start_bin,ocal_noise_end_bin,dac_in_i,dac_in_q] = ocal_tc.ocal_adc_testcase_gen(dfe_mode)
      
  for chirp_idx in range(no_of_chirps):
    if(ocal_testcase_en==1):
      xn_i = xn_i_ocal[0:filter_tc_depth]
      xn_q = xn_q_ocal[0:filter_tc_depth]
    elif(random_input==1):
      xn_i_random = np.random.randint(-2,1,filter_tc_depth)
      xn_q_random = np.random.randint(-2,1,filter_tc_depth)
      xn_i        = xn_i_random.copy()
      xn_q        = xn_q_random.copy()
      

      k=0
      with open((MODEL_PATH+"/fft/test_cases/%s/adc%s_i_tc_dump.txt"%(FOLDER,ch_idx)), "r") as rtl_adc_i_file:
        for line in itertools.islice(rtl_adc_i_file,chirp_idx*filter_tc_depth , (chirp_idx*filter_tc_depth)+filter_tc_depth):
          xn_i_random[k] = int(line,2)
          k=k+1
      k=0
      with open((MODEL_PATH+"/fft/test_cases/%s/adc%s_q_tc_dump.txt"%(FOLDER,ch_idx)), "r") as rtl_adc_q_file:
        for line in itertools.islice(rtl_adc_q_file,chirp_idx*filter_tc_depth , (chirp_idx*filter_tc_depth)+filter_tc_depth):
          xn_q_random[k] = int(line,2)
          k=k+1

      for j in range(0,filter_tc_depth):
          FILE_FILTER_IN_REAL.write("%s\n"%(np.binary_repr(xn_i_random[j],2)))
          FILE_FILTER_IN_IMAG.write("%s\n"%(np.binary_repr(xn_q_random[j],2)))
      
      for i in range(filter_tc_depth):
          if(xn_i_random[i]==0):
            xn_i[i] = -1
          elif(xn_i_random[i]== 3):
            xn_i[i] = 1
          else:
            xn_i[i] = 0
      
      for i in range(filter_tc_depth):
          if(xn_q_random[i]==0):
            xn_q[i] = -1
          elif(xn_q_random[i]== 3):
            xn_q[i] = 1
          else:
            xn_q[i] = 0

    else:
      xn_i = np.random.randint(-1,1,32768)
      xn_q = np.random.randint(-1,1,32768)
      data1 = "adc_data_thermo_noise_112p5MSPS.txt"
      data2 = "adc_data_thermo_noise_225MSPS.txt"
      data3 = "adc_data_thermo_nonoise_112p5MSPS.txt"
      data4 = "adc_data_thermo_nonoise_225MSPS.txt"
      
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(data1)) as my_file_i:
          testsite_array_i = my_file_i.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(data1)) as my_file_q:
          testsite_array_q = my_file_q.readlines()
      
      for i in range(len(xn_i)):
          if(testsite_array_i[i][0:2]=='11'):
            xn_i[i] = 1
          elif(testsite_array_i[i][0:2]=='00'):
            xn_i[i] = -1
          else:
            xn_i[i] = 0
            
      for i in range(len(xn_q)):
          if(testsite_array_q[i][0:2]=='11'):
            xn_q[i] = 1
          elif(testsite_array_q[i][0:2]=='00'):
            xn_q[i] = -1
          else:
            xn_q[i] = 0  
        
    if(ch_idx==0):
      dc_sub_const  = adc0_dc_sub_const
      iq_corr_const = adc0_iq_corr_const
      fft_start_idx = fft0_start_idx
    elif(ch_idx==1):
      dc_sub_const  = adc1_dc_sub_const
      iq_corr_const = adc1_iq_corr_const
      fft_start_idx = fft1_start_idx
    elif(ch_idx==2):
      dc_sub_const  = adc2_dc_sub_const
      iq_corr_const = adc2_iq_corr_const
      fft_start_idx = fft2_start_idx
    else:
      dc_sub_const  = adc3_dc_sub_const
      iq_corr_const = adc3_iq_corr_const
      fft_start_idx = fft3_start_idx

    if(pattern_en==1 and pattern_mode==0):
      xn_i = np.hstack([pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i,pat_xn_i])
      xn_q = np.hstack([pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q,pat_xn_q])
      iq_swap_en_value = np.binary_repr(iq_swap_en,4)
      if((iq_swap_en_value[0]=='1' and ch_idx==3) or (iq_swap_en_value[1]=='1' and ch_idx==2) or (iq_swap_en_value[2]=='1' and ch_idx==1) or (iq_swap_en_value[3]=='1' and ch_idx==0)):
        xn_i , xn_q = xn_q , xn_i
    
    [adc_out,f0_in,f0_out_t,f0_out,f1_in,f1_out_t,f1_out,f2_in,f2_out_t,f2_out,f3_in,f3_out_t,f3_out,f4r_in,f4r_out_t,f4r_out,f4c_i_in,f4c_q_in,f4c_i_out_t,f4c_q_out_t,f4c_i_out,f4c_q_out]=fm.dfe_filter_model(xn_i,xn_q,dc_sub_const,iq_corr_const,iq_corr_bypass,f4c_coeff_set,bypass,filter_scale,delay_match,adc_capt_inv_data_launch,pattern_en)
    
    if(pattern_en==1 and pattern_mode==1):
      if(chirp_pat_idx==int(4096/FFT_SIZE)):
        chirp_pat_idx = 0
      signal_qt_int  = fft_pattern_iq[(chirp_pat_idx*FFT_SIZE):(chirp_pat_idx*FFT_SIZE)+FFT_SIZE]
      chirp_pat_idx = chirp_pat_idx + 1
    else:
      signal_qt_int =  adc_out[adc_start_index:FFT_SIZE+adc_start_index]
    
    signal_qt_w1 = blackman_w_qt_int*signal_qt_int 
      
    signal_qt_w2 = signal_qt_w1
    I = signal_resolution
    F = signal_resolution-I
    S = 1
    signal_qt_w = ft.quantize_int(signal_qt_w2,I,F,S)
 
    
    for i in range(len(signal_qt_int)):
      reim_join_str_tmp = ("%s%s\n"%(np.binary_repr(int(np.imag(signal_qt_int[i])),input_resolution),np.binary_repr(int(np.real(signal_qt_int[i])),input_resolution)))
      FILE_FILTER_OUT.write("%.8x\n" %(int(reim_join_str_tmp,2)))
    
    for j in range(0,FFT_SIZE,2):
      reim_join_str_tmp = ("%s%s%s%s"%(np.binary_repr(int(np.imag(signal_qt_int[j+1])),input_resolution),np.binary_repr(int(np.real(signal_qt_int[j+1])),input_resolution),np.binary_repr(int(np.imag(signal_qt_int[j])),input_resolution),np.binary_repr(int(np.real(signal_qt_int[j])),input_resolution)))
      FILE_FFT_BYPASS_H.write("%.16x\n"  %(int(reim_join_str_tmp,2)))
    
    if(ocal_snr_calc==1):
        FFT_out_full=ft.fft_4414(signal_qt_w)
        FFT_out =  FFT_out_full[fft_start_idx:fft_start_idx+Numsamp]
        FFT_data_ocal = np.array(FFT_out.copy())
        power_bins = (np.abs(FFT_data_ocal))**2
        signal_power = 0
        noise_power = 0
        ocal_sig_scale_factor1 = 32+16
        ocal_noise_scale_factor1 = 32
        snr_scale_factor = 8
        for i in range(ocal_signal_start_bin,ocal_signal_end_bin,1):
            signal_power_bins_scaled =  np.floor(power_bins[i]/(2**(ocal_sig_scale_factor1)))
            signal_power = signal_power + signal_power_bins_scaled
        for i in range(ocal_noise_start_bin,ocal_noise_end_bin,1):
            noise_power_bins_scaled =  np.floor(power_bins[i]/(2**(ocal_noise_scale_factor1)))
            noise_power = noise_power + noise_power_bins_scaled
        print("ocal_pattern_offset=%d"%(ocal_pattern_offset))
        print("ocal_signal_start_bin=%d"%(ocal_signal_start_bin))
        print("ocal_signal_end_bin=%d"%(ocal_signal_end_bin))
        print("ocal_noise_start_bin=%d"%(ocal_noise_start_bin))
        print("ocal_noise_end_bin=%d"%(ocal_noise_end_bin))
        print("ocal_sig_scale_factor1=%d"%(ocal_sig_scale_factor1))
        print("ocal_noise_scale_factor1=%d"%(ocal_noise_scale_factor1))
        print("snr_scale_factor=%d"%(snr_scale_factor))
        print("Signal_Power=%d"%(signal_power))
        print("Noise_Power:%d"%(noise_power))
        print("SNR expected:%d"%((signal_power/noise_power)*2**snr_scale_factor))
        print("SNR_dB:%f"%(10*np.log10(signal_power*(2**(ocal_sig_scale_factor1-ocal_noise_scale_factor1))/noise_power)))
        power_bins_dB = 10*np.log10(power_bins)
        plt.plot(power_bins_dB)
        sys.exit()
    elif(data_tx_mode != 0):     
      FFT_out_full=ft.fft_4414(signal_qt_w)
      FFT_out =  FFT_out_full[fft_start_idx:fft_start_idx+Numsamp]
          
      if(compress_mode=="0"):
        FFT_data_mode0 = np.array(FFT_out.copy())
        FFT_data_mode0 = FFT_data_mode0/(2**(compression_scale0))
        I = 32
        F = 0
        S = 1
        FFT_data_mode0_int = ft.quantize_int(FFT_data_mode0,I,F,S)
      if(compress_mode=="1A" or compress_mode=="1B" or compress_mode=="1C"):
        FFT_data_mode1 = np.array(FFT_out.copy())
        FFT_data_mode1_dummy = np.array(FFT_out.copy())
        FFT_data_mode1_float16_real = np.real(np.array(FFT_out.copy())).astype('f2')
        FFT_data_mode1_float16_imag = np.imag(np.array(FFT_out.copy())).astype('f2')
        FFT_data_mode1 = FFT_data_mode1/(2**(compression_scale1))
        I = 32
        F = 0
        S = 1
        FFT_data_mode1_int = ft.quantize_int(FFT_data_mode1,I,F,S)
      elif(compress_mode=="2"):
        FFT_data_mode2 = np.array(FFT_out.copy())
        FFT_data_mode2 = FFT_data_mode2/(2**(compression_scale2))
        I = 16
        F = 0
        S = 1
        FFT_data_mode2_int = ft.quantize_int(FFT_data_mode2,I,F,S)
      elif(compress_mode=="3A" or compress_mode=="3B"):
        FFT_data_mode3 = np.array(FFT_out.copy())
        FFT_data_mode3 = FFT_data_mode3/(2**(compression_scale3))
        FFT_data_mode3_real_int = np.real(FFT_data_mode3).astype('f2')
        FFT_data_mode3_imag_int = np.imag(FFT_data_mode3).astype('f2')
        FFT_data_mode3_real_fixed = np.floor(FFT_data_mode3_real_int.astype('float') * (2**compression_scale3))
        FFT_data_mode3_imag_fixed = np.floor(FFT_data_mode3_imag_int.astype('float') * (2**compression_scale3))
        FFT_data_mode3_real_fixed [FFT_data_mode3_real_fixed == -np.inf] = -(2**31)  
        FFT_data_mode3_real_fixed [FFT_data_mode3_real_fixed ==  np.inf] =  (2**31)-1   
        FFT_data_mode3_imag_fixed [FFT_data_mode3_imag_fixed == -np.inf] = -(2**31)   
        FFT_data_mode3_imag_fixed [FFT_data_mode3_imag_fixed ==  np.inf] =  (2**31)-1
        I = 32
        F = 0
        S = 1
        FFT_data_mode3_real_fixed_int = ft.quantize_int(FFT_data_mode3_real_fixed,I,F,S) 
        FFT_data_mode3_imag_fixed_int = ft.quantize_int(FFT_data_mode3_imag_fixed,I,F,S)   
        FFT_data_mode3_fixed_int = FFT_data_mode3_real_fixed_int + 1j*FFT_data_mode3_imag_fixed_int
        FFT_IEEE_754_f16_real = ['%s' % h for h in FFT_data_mode3_real_int.view(dtype='u2')]
        FFT_IEEE_754_f16_imag = ['%s' % h for h in FFT_data_mode3_imag_int.view(dtype='u2')]
      
      for i in range(len(FFT_out)):
        if(compress_mode=="0"):
          #Compress Mode 0
          reim_str0 = ("%s%s"%(np.binary_repr(int(np.imag(FFT_data_mode0_int[i])),32),np.binary_repr(int(np.real(FFT_data_mode0_int[i])),32)))      
          reim_hex_str0 = ("%.16x"%(int(reim_str0,2)))
          FFT_OUT_M0_REIM_H.write("%s\n"%(reim_hex_str0))
          DFC_OUT_M0_REIM_H.write("%s\n"%(reim_hex_str0))
          CSI_OUT_M0_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str0)))
        elif(compress_mode=="1A" or compress_mode=="1B" or compress_mode=="1C"):
          #Compress Mode 1
          FFT_re_data_mode1 = int(np.real(FFT_data_mode1_int[i]))
          FFT_im_data_mode1 = int(np.imag(FFT_data_mode1_int[i]))
          re_val1 , im_val1  = compress_8bit.compress_8bit_fn(FFT_re_data_mode1,FFT_im_data_mode1)
          FFT_data_mode1_dummy[i] = re_val1 + (1j*im_val1)
          reim_str1      = ("%s%s%s"%(np.binary_repr(0,48),np.binary_repr(im_val1,32)[24:32],np.binary_repr(re_val1,32)[24:32]))
          reim_hex_str1    = ("%.16x"%(int(reim_str1,2)))
          reim_hex_str1_val = ("%.4x"%(int(reim_str1,2)))    
          re_val1_decomp , im_val1_decomp  = compress_8bit.decompress_8bit_fn(re_val1,im_val1)
          reim_str1_decomp_real_val = np.int32(re_val1_decomp)
          reim_str1_decomp_imag_val = np.int32(im_val1_decomp)
          re_decomp_real_hex_str = ("%s"%(np.binary_repr(reim_str1_decomp_real_val,32)))
          re_decomp_imag_hex_str = ("%s"%(np.binary_repr(reim_str1_decomp_imag_val,32)))
          reim_hex_str1_decomp = ("%.8x%.8x"%(int(re_decomp_imag_hex_str,2),int(re_decomp_real_hex_str,2)))
          reim_str1_decomp_real_val_scaled = reim_str1_decomp_real_val/(2**(compression_scale3))
          reim_str1_decomp_imag_val_scaled = reim_str1_decomp_imag_val/(2**(compression_scale3))
          decomp_8to16_real_data = np.float16(reim_str1_decomp_real_val_scaled)
          decomp_8to16_imag_data = np.float16(reim_str1_decomp_imag_val_scaled)
          FFT_data_mode1_float16_real[i] = decomp_8to16_real_data
          FFT_data_mode1_float16_imag[i] = decomp_8to16_imag_data
          decomp_8to16_real_str  = ("%s"%(np.binary_repr(decomp_8to16_real_data.view(dtype='u2'),16)))
          decomp_8to16_imag_str  = ("%s"%(np.binary_repr(decomp_8to16_imag_data.view(dtype='u2'),16)))
          decomp_8to16_reim_str  = ("%s%s"%(decomp_8to16_imag_str,decomp_8to16_real_str))
          decomp_8to16_reim_hex_str = ("%.8x"%(int(decomp_8to16_reim_str,2)))
          FFT_OUT_M1_REIM_H.write("%s\n"%(reim_hex_str1))
          FFT_OUT_M1A_REIM_H.write("%s\n"%(reim_hex_str1_val))
          FFT_OUT_M1C_REIM_H.write("%s\n"%(decomp_8to16_reim_hex_str))
          DFC_OUT_M1B_REIM_H.write("%s\n"%(reim_hex_str1_decomp))
          CSI_OUT_M1B_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str1_decomp)))
        elif(compress_mode=="2"):
          #Compress Mode 2 
          reim_str2 = ("%s%s"%(np.binary_repr(int(np.imag(FFT_data_mode2_int[i])),16),np.binary_repr(int(np.real(FFT_data_mode2_int[i])),16)))
          reim_hex_str2 = ("%.16x"%(int(reim_str2,2)))
          FFT_OUT_M2_REIM_H.write("%s\n"%(reim_hex_str2))
          FFT_OUT_M2_NO_SE_H.write("%s\n"%(reim_hex_str2[8:16]))
        elif(compress_mode=="3A" or compress_mode=="3B"):
          #Compress Mode 3 
          re_str3   = ("%s"%(np.binary_repr(FFT_data_mode3_real_int[i].view(dtype='u2'),16)))
          im_str3   = ("%s"%(np.binary_repr(FFT_data_mode3_imag_int[i].view(dtype='u2'),16)))   
          reim_str3 = ("%s%s"%(im_str3,re_str3))
          reim_hex_str3 = ("%.16x"%(int(reim_str3,2)))
          re_str_fixed = ("%s"%(np.binary_repr(int(np.real(FFT_data_mode3_real_fixed_int[i])),32)))
          im_str_fixed = ("%s"%(np.binary_repr(int(np.real(FFT_data_mode3_imag_fixed_int[i])),32)))
          reim_str_fixed = ("%s%s"%(im_str_fixed,re_str_fixed))
          reim_hex_str_fixed = ("%.16x"%(int(reim_str_fixed,2)))
          FFT_OUT_M3_REIM_H.write("%s\n"%(reim_hex_str3))
          FFT_OUT_M3_NO_SE_H.write("%s\n"%(reim_hex_str3[8:16]))
          DFC_OUT_M3B_REIM_H.write("%s\n"%(reim_hex_str_fixed))
          CSI_OUT_M3B_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str_fixed)))
      if(Numsamp%4==0 and data_tx_mode==1):
        for i in range(0,len(FFT_out),4):
          if(compress_mode=="1A"):
            #Compress Mode 1 
            reim_str1_join = ("%s%s%s%s%s%s%s%s"%(np.binary_repr(int(np.imag(FFT_data_mode1_dummy[i+3])),32)[24:32],np.binary_repr(int(np.real(FFT_data_mode1_dummy[i+3])),32)[24:32],np.binary_repr(int(np.imag(FFT_data_mode1_dummy[i+2])),32)[24:32],np.binary_repr(int(np.real(FFT_data_mode1_dummy[i+2])),32)[24:32],np.binary_repr(int(np.imag(FFT_data_mode1_dummy[i+1])),32)[24:32],np.binary_repr(int(np.real(FFT_data_mode1_dummy[i+1])),32)[24:32],np.binary_repr(int(np.imag(FFT_data_mode1_dummy[i])),32)[24:32],np.binary_repr(int(np.real(FFT_data_mode1_dummy[i])),32)[24:32]))
            reim_hex_str1_join = ("%.16x"%(int(reim_str1_join,2)))
            DFC_OUT_M1A_REIM_H.write("%s\n"%(reim_hex_str1_join))
            CSI_OUT_M1A_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str1_join)))
      if(Numsamp%2==0 and data_tx_mode==1):
        for i in range(0,len(FFT_out),2):
          if(compress_mode=="2"):
            #Compress Mode 2 
            reim_str2_join = ("%s%s%s%s"%(np.binary_repr(int(np.imag(FFT_data_mode2_int[i+1])),16),np.binary_repr(int(np.real(FFT_data_mode2_int[i+1])),16),np.binary_repr(int(np.imag(FFT_data_mode2_int[i])),16),np.binary_repr(int(np.real(FFT_data_mode2_int[i])),16)))
            reim_hex_str2_join = ("%.16x"%(int(reim_str2_join,2)))
            DFC_OUT_M2_REIM_H.write("%s\n"%(reim_hex_str2_join))
            CSI_OUT_M2_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str2_join)))
          elif(compress_mode=="3A"):
            #Compress Mode 3 
            reim_str3_join = ("%s%s%s%s"%(np.binary_repr(FFT_data_mode3_imag_int[i+1].view(dtype='u2'),16),np.binary_repr(FFT_data_mode3_real_int[i+1].view(dtype='u2'),16),np.binary_repr(FFT_data_mode3_imag_int[i].view(dtype='u2'),16),np.binary_repr(FFT_data_mode3_real_int[i].view(dtype='u2'),16)))
            reim_hex_str3_join = ("%.16x"%(int(reim_str3_join,2)))
            DFC_OUT_M3A_REIM_H.write("%s\n"%(reim_hex_str3_join))
            CSI_OUT_M3A_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str3_join)))
          elif(compress_mode=="1C"):
            #Compress Mode 3 
            reim_str1_join = ("%s%s%s%s"%(np.binary_repr(FFT_data_mode1_float16_imag[i+1].view(dtype='u2'),16),np.binary_repr(FFT_data_mode1_float16_real[i+1].view(dtype='u2'),16),np.binary_repr(FFT_data_mode1_float16_imag[i].view(dtype='u2'),16),np.binary_repr(FFT_data_mode1_float16_real[i].view(dtype='u2'),16)))
            reim_hex_str1_join = ("%.16x"%(int(reim_str1_join,2)))
            DFC_OUT_M1C_REIM_H.write("%s\n"%(reim_hex_str1_join))
            CSI_OUT_M1C_REIM_H.write("%s\n"%(rev_hex_str(reim_hex_str1_join)))
    
  FILE_FILTER_IN_REAL.close()
  FILE_FILTER_IN_IMAG.close()
  FILE_WINDOW_R.close()
  FILE_FILTER_OUT.close()
  FD_FFT_COREIM1.close()
  FD_FFT_COREIM2.close()
  FILE_FFT_BYPASS_H.close()
  FFT_OUT_M0_REIM_H.close()
  FFT_OUT_M1_REIM_H.close()
  FFT_OUT_M1A_REIM_H.close()
  FFT_OUT_M1C_REIM_H.close()
  FFT_OUT_M2_REIM_H.close()
  FFT_OUT_M2_NO_SE_H.close()
  FFT_OUT_M3_REIM_H.close()
  FFT_OUT_M3_NO_SE_H.close()
  DFC_OUT_M3A_REIM_H.close()
  DFC_OUT_M3B_REIM_H.close()
  DFC_OUT_M0_REIM_H.close()
  DFC_OUT_M1A_REIM_H.close()
  DFC_OUT_M1B_REIM_H.close()
  DFC_OUT_M1C_REIM_H.close()
  DFC_OUT_M2_REIM_H.close()
  CSI_OUT_M0_REIM_H.close()
  CSI_OUT_M1A_REIM_H.close()
  CSI_OUT_M1B_REIM_H.close()
  CSI_OUT_M1C_REIM_H.close()
  CSI_OUT_M2_REIM_H.close()
  CSI_OUT_M3A_REIM_H.close()
  CSI_OUT_M3B_REIM_H.close()


if(data_tx_mode!=0):
  if(compress_mode=="0" or compress_mode=="1B" or compress_mode=="3B"):
    for mode_idx in [compress_mode]:
      ch0_data = ("golden_ch0_dfc_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch1_data = ("golden_ch1_dfc_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch2_data = ("golden_ch2_dfc_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch3_data = ("golden_ch3_dfc_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch0_data)) as ch0_file:
        ch0_array = ch0_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch1_data)) as ch1_file:
        ch1_array = ch1_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch2_data)) as ch2_file:
        ch2_array = ch2_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch3_data)) as ch3_file:
        ch3_array = ch3_file.readlines()
      
      ch0_data_rev = ("golden_ch0_csi_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch1_data_rev = ("golden_ch1_csi_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch2_data_rev = ("golden_ch2_csi_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      ch3_data_rev = ("golden_ch3_csi_out_TxMode1_DataSize%s_hex.txt"%(mode_idx))
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch0_data_rev)) as ch0_file_rev:
        ch0_array_rev = ch0_file_rev.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch1_data_rev)) as ch1_file_rev:
        ch1_array_rev = ch1_file_rev.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch2_data_rev)) as ch2_file_rev:
        ch2_array_rev = ch2_file_rev.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch3_data_rev)) as ch3_file_rev:
        ch3_array_rev = ch3_file_rev.readlines()
      
      if(data_tx_mode==3):
        DFC_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        CSI_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for s_idx in range(Numsamp):
          for c_idx in range(no_of_chirps):
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch0_array[s_idx + (c_idx*Numsamp)]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch1_array[s_idx + (c_idx*Numsamp)]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch2_array[s_idx + (c_idx*Numsamp)]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch3_array[s_idx + (c_idx*Numsamp)]))
        DFC_OUT_CHANNEL_TRANS_REIM_H.close()
        for s_idx in range(Numsamp):
          for c_idx in range(no_of_chirps):
            CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch0_array_rev[s_idx + (c_idx*Numsamp)]))
            CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch1_array_rev[s_idx + (c_idx*Numsamp)]))
            CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch2_array_rev[s_idx + (c_idx*Numsamp)]))
            CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch3_array_rev[s_idx + (c_idx*Numsamp)]))
        CSI_OUT_CHANNEL_TRANS_REIM_H.close()
      elif(data_tx_mode==2):
        DFC_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        CSI_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for s_idx in range(Numsamp):
          for ch_idx in range(4):
            for c_idx in range(no_of_chirps):
              if(ch_idx==0):
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch0_array[s_idx + (c_idx*Numsamp)]))
              elif(ch_idx==1):
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch1_array[s_idx + (c_idx*Numsamp)]))
              elif(ch_idx==2):
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch2_array[s_idx + (c_idx*Numsamp)]))
              else:
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch3_array[s_idx + (c_idx*Numsamp)]))
        DFC_OUT_CHIRP_TRANS_REIM_H.close()
        for s_idx in range(Numsamp):
          for ch_idx in range(4):
            for c_idx in range(no_of_chirps):
              if(ch_idx==0):
                CSI_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch0_array_rev[s_idx + (c_idx*Numsamp)]))
              elif(ch_idx==1):
                CSI_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch1_array_rev[s_idx + (c_idx*Numsamp)]))
              elif(ch_idx==2):
                CSI_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch2_array_rev[s_idx + (c_idx*Numsamp)]))
              else:
                CSI_OUT_CHIRP_TRANS_REIM_H.write("%s"%(ch3_array_rev[s_idx + (c_idx*Numsamp)]))
        CSI_OUT_CHIRP_TRANS_REIM_H.close()
  
  if(compress_mode=="1A"):
    for mode_idx in [compress_mode]:
      ch0_data = ("golden_ch0_fft_out_DataSize%s_hex.txt"%(mode_idx))
      ch1_data = ("golden_ch1_fft_out_DataSize%s_hex.txt"%(mode_idx))
      ch2_data = ("golden_ch2_fft_out_DataSize%s_hex.txt"%(mode_idx))
      ch3_data = ("golden_ch3_fft_out_DataSize%s_hex.txt"%(mode_idx))
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch0_data)) as ch0_file:
        ch0_array = ch0_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch1_data)) as ch1_file:
        ch1_array = ch1_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch2_data)) as ch2_file:
        ch2_array = ch2_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch3_data)) as ch3_file:
        ch3_array = ch3_file.readlines()
      
      if(data_tx_mode==3):
        DFC_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for s_idx in range(Numsamp):
          for c_idx in range(no_of_chirps):
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch3_array[s_idx + (c_idx*Numsamp)][0:4]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch2_array[s_idx + (c_idx*Numsamp)][0:4]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch1_array[s_idx + (c_idx*Numsamp)][0:4]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s\n"%(ch0_array[s_idx + (c_idx*Numsamp)][0:4]))
        DFC_OUT_CHANNEL_TRANS_REIM_H.close()
      elif(data_tx_mode==2):
        DFC_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        ctr =0
        data_prev =""
        for s_idx in range(Numsamp):
          for ch_idx in range(4):
            for c_idx in range(no_of_chirps):
              if(ch_idx==0):
                data = ("%s"%(ch0_array[s_idx + (c_idx*Numsamp)][0:4]))
              elif(ch_idx==1):
                data = ("%s"%(ch1_array[s_idx + (c_idx*Numsamp)][0:4]))
              elif(ch_idx==2):
                data = ("%s"%(ch2_array[s_idx + (c_idx*Numsamp)][0:4]))
              else:
                data = ("%s"%(ch3_array[s_idx + (c_idx*Numsamp)][0:4]))
              data_prev = data + data_prev
              if(ctr==3):
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s\n"%(data_prev))
                data_prev =""
                ctr = 0
              else:
                ctr = ctr + 1
        DFC_OUT_CHIRP_TRANS_REIM_H.close()
  
  if(compress_mode=="1A"):
    for mode_idx in [compress_mode]:
      if(data_tx_mode==2):
        file1 = ("golden_dfc_out_TxMode2_DataSize%s_hex.txt"%(mode_idx))
        with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(file1)) as file1_h:
          file1_array = file1_h.readlines()
        CSI_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for data_idx in range(len(file1_array)):
          CSI_OUT_CHIRP_TRANS_REIM_H.write("%s\n"%(rev_hex_str(file1_array[data_idx][0:16])))
        CSI_OUT_CHIRP_TRANS_REIM_H.close()
      elif(data_tx_mode==3):
        file2 = ("golden_dfc_out_TxMode3_DataSize%s_hex.txt"%(mode_idx))
        with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(file2)) as file2_h:
          file2_array = file2_h.readlines()
        CSI_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for data_idx in range(len(file2_array)):
          CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s\n"%(rev_hex_str(file2_array[data_idx][0:16])))
        CSI_OUT_CHANNEL_TRANS_REIM_H.close()
      
  
  if(compress_mode=="2" or compress_mode=="3A" or compress_mode=="1C"):
    for mode_idx in [compress_mode]:
      if(mode_idx=="2"): 
        ch0_data = ("golden_ch0_fft_out_DataSize%sA_hex.txt"%(mode_idx))
        ch1_data = ("golden_ch1_fft_out_DataSize%sA_hex.txt"%(mode_idx))
        ch2_data = ("golden_ch2_fft_out_DataSize%sA_hex.txt"%(mode_idx))
        ch3_data = ("golden_ch3_fft_out_DataSize%sA_hex.txt"%(mode_idx))
      else: 
        ch0_data = ("golden_ch0_fft_out_DataSize%s_hex.txt"%(mode_idx))
        ch1_data = ("golden_ch1_fft_out_DataSize%s_hex.txt"%(mode_idx))
        ch2_data = ("golden_ch2_fft_out_DataSize%s_hex.txt"%(mode_idx))
        ch3_data = ("golden_ch3_fft_out_DataSize%s_hex.txt"%(mode_idx))
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch0_data)) as ch0_file:
        ch0_array = ch0_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch1_data)) as ch1_file:
        ch1_array = ch1_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch2_data)) as ch2_file:
        ch2_array = ch2_file.readlines()
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(ch3_data)) as ch3_file:
        ch3_array = ch3_file.readlines()
      
      if(data_tx_mode==3):
        DFC_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for s_idx in range(Numsamp):
          for c_idx in range(no_of_chirps):
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch1_array[s_idx + (c_idx*Numsamp)][0:8]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s\n"%(ch0_array[s_idx + (c_idx*Numsamp)][0:8]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s"%(ch3_array[s_idx + (c_idx*Numsamp)][0:8]))
            DFC_OUT_CHANNEL_TRANS_REIM_H.write("%s\n"%(ch2_array[s_idx + (c_idx*Numsamp)][0:8]))
        DFC_OUT_CHANNEL_TRANS_REIM_H.close()
      elif(data_tx_mode==2):
        DFC_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_dfc_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        ctr =0
        data_prev =""
        for s_idx in range(Numsamp):
          for ch_idx in range(4):
            for c_idx in range(no_of_chirps):
              if(ch_idx==0):
                data = ("%s"%(ch0_array[s_idx + (c_idx*Numsamp)][0:8]))
              elif(ch_idx==1):
                data = ("%s"%(ch1_array[s_idx + (c_idx*Numsamp)][0:8]))
              elif(ch_idx==2):
                data = ("%s"%(ch2_array[s_idx + (c_idx*Numsamp)][0:8]))
              else:
                data = ("%s"%(ch3_array[s_idx + (c_idx*Numsamp)][0:8]))
              if(ctr==1):
                DFC_OUT_CHIRP_TRANS_REIM_H.write("%s%s\n"%(data,data_prev))
              data_prev = data
              if(ctr==0):
                ctr = 1
              else:
                ctr = 0
        DFC_OUT_CHIRP_TRANS_REIM_H.close()
  
  if(compress_mode=="2" or compress_mode=="3A" or compress_mode=="1C"):
    for mode_idx in [compress_mode]:
    
      if(data_tx_mode==2):
        file1 = ("golden_dfc_out_TxMode2_DataSize%s_hex.txt"%(mode_idx))
        with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(file1)) as file1_h:
          file1_array = file1_h.readlines()
        CSI_OUT_CHIRP_TRANS_REIM_H   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode2_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for data_idx in range(len(file1_array)):
          CSI_OUT_CHIRP_TRANS_REIM_H.write("%s\n"%(rev_hex_str(file1_array[data_idx][0:16])))
        CSI_OUT_CHIRP_TRANS_REIM_H.close()
      elif(data_tx_mode==3):
        file2 = ("golden_dfc_out_TxMode3_DataSize%s_hex.txt"%(mode_idx))
        with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(file2)) as file2_h:
          file2_array = file2_h.readlines()
        CSI_OUT_CHANNEL_TRANS_REIM_H = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_csi_out_TxMode3_DataSize%s_hex.txt"%(mode_idx)), "w")  
        for data_idx in range(len(file2_array)):
          CSI_OUT_CHANNEL_TRANS_REIM_H.write("%s\n"%(rev_hex_str(file2_array[data_idx][0:16])))
        CSI_OUT_CHANNEL_TRANS_REIM_H.close()
else:      
  if(FFT_SIZE%2==0):
    for ch_idx in range(4):
      file1 = ("golden_ch%s_dfc_out_TxMode0_hex.txt"%(ch_idx))
      with open(MODEL_PATH+"/fft/test_cases/fft_top/%s"%(file1)) as file1_h:
        file1_array = file1_h.readlines()
      CSI_OUT_FILE   = open((MODEL_PATH+"/fft/test_cases/fft_top/golden_ch%s_csi_out_TxMode0_hex.txt"%(ch_idx)), "w")  
      for data_idx in range(len(file1_array)):
        CSI_OUT_FILE.write("%s\n"%(rev_hex_str(file1_array[data_idx][0:16])))
      CSI_OUT_FILE.close()       

print("Test Case Generated")
print("Creating Expected data file")
if(data_tx_mode==0):
  for ch_idx in range(4):
    cmd = ("cp %s/fft/test_cases/fft_top/golden_ch%s_csi_out_TxMode0_hex.txt %s/fft/test_cases/fft_top/expected_ch%s_data_hex.txt"%(MODEL_PATH,ch_idx,MODEL_PATH,ch_idx))
    print(cmd)
    os.system(cmd)
elif(data_tx_mode==1):
  for ch_idx in range(4):
    cmd = ("cp %s/fft/test_cases/fft_top/golden_ch%s_csi_out_TxMode1_DataSize%s_hex.txt %s/fft/test_cases/fft_top/expected_ch%s_data_hex.txt"%(MODEL_PATH,ch_idx,compress_mode,MODEL_PATH,ch_idx))
    print(cmd)
    os.system(cmd)
else:
    cmd = ("cp %s/fft/test_cases/fft_top/golden_csi_out_TxMode%s_DataSize%s_hex.txt %s/fft/test_cases/fft_top/expected_ch0_data_hex.txt"%(MODEL_PATH,data_tx_mode,compress_mode,MODEL_PATH))
    print(cmd)
    os.system(cmd)
    open(MODEL_PATH+"/fft/test_cases/fft_top/expected_ch1_data_hex.txt","w").close()
    open(MODEL_PATH+"/fft/test_cases/fft_top/expected_ch2_data_hex.txt","w").close()
    open(MODEL_PATH+"/fft/test_cases/fft_top/expected_ch3_data_hex.txt","w").close()





#%%
#plt.close('all')
#eps = 1e-18
#t = np.arange(0,Numsamp)
#xn_win = np.hanning(len(xn_i[0:32769]))
#win_out = xn_win[0:32768] * xn_i[0:32768]
#FFT_out = np.fft.fft(win_out)
#FFT_abs = (np.abs(FFT_out)**2) 
#p_FFT = FFT_abs/np.max(FFT_abs)
#spower = np.sum(p_FFT[255:258])
#npower = np.sum(p_FFT[3:342]) - spower
#plt.figure(1)
#plt.plot(10*np.log10(p_FFT[3:342]))
#SNR = 10*np.log10(spower/npower)
#print(SNR)
#plt.figure(2)
#plt.semilogx(10*np.log10(FFT_abs), linewidth=2, color='r', label='MagSpec')
#
#plt.figure(1)
#xn_win2 = np.hanning(len(f0_out[0:2737]))
#win_out2 = xn_win2[0:2736] * f0_out[0:2736]
#fft_f0_out = np.fft.fft(win_out2)
#FFT_abs2 = (np.abs(fft_f0_out)**2) 
#p_FFT2 = FFT_abs2/np.max(FFT_abs2)
#plt.plot(10*np.log10(p_FFT2))
#
#plt.figure(1)
#xn_win3 = np.hanning(len(f2_in[50:512+50]))
#win_out3 = xn_win3 * f2_in[50:512+50]
#fft_f3_out = np.fft.fft(win_out3)
#FFT_abs3 = (np.abs(fft_f3_out)**2) 
#p_FFT3 = FFT_abs3/np.max(FFT_abs3)
#plt.plot(10*np.log10(p_FFT3))
#plt.show()
#plt.figure(1)
#
#xn_win4 = np.hanning(len(f3_in[50:256+50]))
#win_out4 = xn_win4 * f3_in[50:256+50]
#fft_f4_out = np.fft.fft(win_out4)
#FFT_abs4 = (np.abs(fft_f4_out)**2) 
#p_FFT4 = FFT_abs4/np.max(FFT_abs4)
#plt.plot(10*np.log10(p_FFT4))
#plt.show()
#
#xn_win5 = np.hanning(len(f4r_in[50:256+50]))
#win_out5 = xn_win5 * f4r_in[50:256+50]
#fft_f5_out = np.fft.fft(win_out5)
#FFT_abs5 = (np.abs(fft_f5_out)**2) 
#p_FFT5 = FFT_abs4/np.max(FFT_abs5)
#plt.plot(10*np.log10(p_FFT5))
#plt.show()
#
#
#plt.figure(1)
#xn_win4 = np.blackman(len(f4r_in))
#win_out4 = xn_win4 * f4r_in
#fft_f4r_in = np.fft.fft(win_out4)
#FFT_abs4 = (np.abs(fft_f4r_in)**2) 
#p_FFT4 = FFT_abs4/np.max(FFT_abs4)
#plt.plot(10*np.log10(p_FFT4))
#plt.show()
#
#plt.figure(1)
#xn_win5 = np.hanning(len(f4r_out))
#win_out5 = xn_win5 * f4r_out
#fft_f4r_out = np.fft.fft(win_out5)
#FFT_abs5 = (np.abs(fft_f4r_out)**2) 
#p_FFT5 = FFT_abs5/np.max(FFT_abs5)
#plt.plot(10*np.log10(p_FFT5))
#plt.show()
#
##plt.figure(1)
##xn_win5 = np.hanning(len(f4r_out[0:716]))
##win_out5 = xn_win5[0:716] * f4r_out[0:716]
##fft_f4r_out = np.fft.fft(win_out5)
##p_FFT5 = np.abs(fft_f4r_out) ** 2
##plt.plot(10*np.log10(p_FFT5)-27-15-20)
##plt.show()
#
#plt.figure(1)
#xn_win7 = np.blackman(len(signal_qt_int))
#win_out7 = xn_win7 * signal_qt_int
#fft_adc_out = np.fft.fft(win_out7)
#FFT_abs7 = (np.abs(fft_adc_out)**2) 
#p_FFT7 = FFT_abs7/np.max(FFT_abs7)
#plt.plot(10*np.log10(p_FFT7))
#plt.show()
##
#plt.figure(2)
#FFT_out = np.abs(FFT_out) ** 2
#FFT_out = FFT_out/np.max(FFT_out)
#plt.plot(10*np.log10(FFT_out))
#plt.show()
#
##plt.figure(100)
##plt.plot(10*np.log10(p_FFT4), label='Input')
##plt.plot(10*np.log10(p_FFT5), label='Output')
##plt.plot(10*np.log10(p_FFT1), label='Output Scaled')
#plt.grid(True)
#plt.legend()
#plt.show()
#
#
#spower = np.sum(p_FFT4[267:271])
#npower = np.sum(p_FFT4[3:358]) - spower
#SNR = 10*np.log10(spower/npower)
#print(SNR)
#
#
#fo_by12_in = f0_in
#fo_by12_op = f0_out_t
#
#
