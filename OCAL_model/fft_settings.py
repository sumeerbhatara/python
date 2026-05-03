import getopt
import sys

def usage():
  print("-h or --help .........Prints this message")
  print("-N or --FFTSIZE......FFT SIZE should 4096,2048.1024,512,256")
  print("-b or --NUMSAMP.......Bin Capture Size..If RegMap fft_bin_capt_size = 441 then this should be 442")
  print("-n or --CHIRPS........No of Chirps")
  print("-m or --DFEMODE.......DFE Modes")


def init() :
  global glb_twiddle_resolution
  global glb_signal_resolution
  global glb_output_resolution
  global glb_Numsamp
  global glb_FFT_SIZE
  global glb_fft0_start_idx
  global glb_fft1_start_idx
  global glb_fft2_start_idx
  global glb_fft3_start_idx
  global glb_input_resolution
  global glb_window_resolution
  global glb_fft_type
  global glb_coeff_scale
  global glb_random_input
  global glb_filter_tc_depth
  global glb_chirps
  global glb_iq_corr_bypass
  global glb_iq_swap_en
  global glb_dfe_mode
  global glb_f4c_coeff_set
  global glb_adc0_dc_sub_const
  global glb_adc1_dc_sub_const
  global glb_adc2_dc_sub_const
  global glb_adc3_dc_sub_const
  global glb_adc0_iq_corr_const
  global glb_adc1_iq_corr_const
  global glb_adc2_iq_corr_const
  global glb_adc3_iq_corr_const
  global glb_compression_scale0
  global glb_compression_scale1
  global glb_compression_scale2
  global glb_compression_scale3
  global glb_gen_Testcase
  global glb_pattern_en
  global glb_pattern_mode
  global glb_compress_mode
  global glb_data_tx_mode
  global glb_no_of_frames
  global glb_adc_capt_inv_data_launch
  global glb_ocal_testcase_en
  global glb_ocal_snr_calc

  
  
  #fft_type parameter selection
  #0:in built FFT 
  #1:radix-4 radix-2 combo DIF FFT used in 4414
  #2:radix-4 radix-2 combo DIF FFT with floating point operations
  #3:radix-4 radix-2 combo DIT FFT with floating point operations
  #4:radix-2 DIT FFT with floating point operations
  #5:radix-4 DIF and radix-2 DIT combo FFT with floating point operations
  glb_fft_type	     = 1  #0:in built FFT 1:radix-4 radix-2 combo DIF FFT used in 4414 
  glb_twiddle_resolution = 32
  glb_signal_resolution  = 32
  glb_output_resolution  = 32
  glb_FFT_SIZE           = 1024		#FFT SIZE 4096,2048.1024,512,256
  glb_Numsamp            = 464		#Bin Capture Size..If RegMap fft_bin_capt_size = 441 then this should be 442
  glb_input_resolution   = 16
  glb_window_resolution  = 17
  #glb_coeff_scale	 =0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
  glb_coeff_scale	 =0.9999999995343387   #int((0xFFFFFFFF*1.0/0x100000000)**0xFFFFFFFF)/(0xFFFFFFFF)
  #glb_coeff_scale	 =0.9999999403953552   #0xFFFFFF*1.0/0x1000000
  #glb_coeff_scale	 =0.9999999403953517   #int((0xFFFFFF*1.0/0x1000000)*0xFFFFFF)/0xFFFFFF
  #glb_coeff_scale	 =0.70710678118654757  #sqrt(2)/2
  #glb_coeff_scale	 =0.7071067807264626   #int(((sqrt(2)/2)*0xFFFFFFFF*1.0/0x100000000)**0xFFFFFFFF)/(0xFFFFFFFF)

  glb_gen_Testcase      = 1
  glb_random_input      = 1
  glb_chirps            = 8
  glb_no_of_frames      = 1
  glb_adc_capt_inv_data_launch = 1

    
  ##############################FILTER RELATED CONFIG##########################
  glb_pattern_en        = 0
  glb_pattern_mode      = 0
  glb_iq_corr_bypass    = 1
  glb_dfe_mode          = 3
  
  argv = sys.argv[1:]
  try:
      opts, args = getopt.getopt(argv, 'hN:b:n:m:',['help', 'FFTSIZE=', 'NUMSAMP=', 'CHIRPS=', 'DFEMODE='])
      print(opts)
      print(args)
  except getopt.GetoptError:
      usage();
      sys.exit(2)
  
  for opt, arg in opts:
      if opt in ('-h', '--help'):
          usage()
          sys.exit(2)
      elif opt in ('-N', '--FFTSIZE'):
          glb_FFT_SIZE = int(arg)
      elif opt in ('-b', '--NUMSAMP'):
          glb_Numsamp= int(arg)
      elif opt in ('-n', '--CHIRPS'):
          glb_chirps = int(arg)
      elif opt in ('-m', '--DFEMODE'):
          glb_dfe_mode = int(arg)
      else:
          usage()
          sys.exit(2)
 
  paramFile = open("rtl_configuration_data.txt")
  params = {}
  for line in paramFile:
    line = line.strip()
    key_value = line.split("=")
    if(len(key_value)==2):
      params[key_value[0].strip()] = key_value[1].strip()
  print(params)
  
  glb_ocal_testcase_en   = int(params["ocal_testcase_en"])
  glb_ocal_snr_calc      = int(params["ocal_snr_calc"])

  glb_FFT_SIZE           = int(params["fftsize"])
  if(glb_ocal_snr_calc==1):
      glb_Numsamp            = int(glb_FFT_SIZE/2)
  else:
      glb_Numsamp            = int(params["fft_bin_capt_size"])
  ping_pong_store_enb    = int(params["ping_pong_store_enb"])
  main_memory_limit      = int(params["main_memory_limit"])
  if(ping_pong_store_enb==1):
    glb_chirps_tmp         = main_memory_limit
  else:
    glb_chirps_tmp         = int(params["no_of_chirps"])
    

  glb_dfe_mode           = int(params["dfe_mode"])
  glb_f4c_coeff_set      = int(params["f4c_coeff_set"])
  glb_iq_corr_bypass     = int(params["iq_corr_bypass"])
  glb_iq_swap_en         = int(params["iq_swap_en"])
  if(int(params["dac_pattern_mode_en"])==1 and int(params["pattern_en"])==1):
    glb_pattern_en         = 0 
  else:
    glb_pattern_en         = int(params["pattern_en"])
  glb_pattern_mode       = int(params["fft_pattern_mode"])
  adc0_dc_sub_real_const = int(params["adc0_dc_sub_real_reg"])
  adc0_dc_sub_imag_const = int(params["adc0_dc_sub_imag_reg"])
  adc1_dc_sub_real_const = int(params["adc1_dc_sub_real_reg"])
  adc1_dc_sub_imag_const = int(params["adc1_dc_sub_imag_reg"])
  adc2_dc_sub_real_const = int(params["adc2_dc_sub_real_reg"])
  adc2_dc_sub_imag_const = int(params["adc2_dc_sub_imag_reg"])
  adc3_dc_sub_real_const = int(params["adc3_dc_sub_real_reg"])
  adc3_dc_sub_imag_const = int(params["adc3_dc_sub_imag_reg"])
  adc0_mult_const_r      = int(params["adc0_iq_corr_reg1"])
  adc0_mult_const_i1     = int(params["adc0_iq_corr_reg2"]) 
  adc0_mult_const_i2     = int(params["adc0_iq_corr_reg3"])
  adc1_mult_const_r      = int(params["adc1_iq_corr_reg1"])
  adc1_mult_const_i1     = int(params["adc1_iq_corr_reg2"]) 
  adc1_mult_const_i2     = int(params["adc1_iq_corr_reg3"])
  adc2_mult_const_r      = int(params["adc2_iq_corr_reg1"])
  adc2_mult_const_i1     = int(params["adc2_iq_corr_reg2"]) 
  adc2_mult_const_i2     = int(params["adc2_iq_corr_reg3"])
  adc3_mult_const_r      = int(params["adc3_iq_corr_reg1"])
  adc3_mult_const_i1     = int(params["adc3_iq_corr_reg2"]) 
  adc3_mult_const_i2     = int(params["adc3_iq_corr_reg3"])
  glb_fft0_start_idx     = int(params["fft0_bin_start_index"])
  glb_fft1_start_idx     = int(params["fft1_bin_start_index"])
  glb_fft2_start_idx     = int(params["fft2_bin_start_index"])
  glb_fft3_start_idx     = int(params["fft3_bin_start_index"])
  glb_data_tx_mode       = int(params["data_tx_mode"])
  compress_mode          = str(params["compress"])
  half_precision_mode    = int(params["half_precision_mode"])
  compress_8bit_mode     = int(params["compress_8bit_mode"])
  glb_no_of_frames       = int(params["no_of_frames"])
  glb_adc_capt_inv_data_launch = int(params["adc_capt_inv_dout_launch"])

  
  if(compress_mode=="1"):
    if(compress_8bit_mode==0):
      glb_compress_mode = "1A"
    elif(compress_8bit_mode==1):
      glb_compress_mode = "1B"
    else:
      glb_compress_mode = "1C"

  elif(compress_mode=="3"):
    if(half_precision_mode==0):
      glb_compress_mode = "3A"
    else:
      glb_compress_mode = "3B"
  else:
    glb_compress_mode = compress_mode

  glb_chirps = glb_chirps_tmp * glb_no_of_frames

  if(glb_dfe_mode==1):
    glb_filter_tc_depth   = int(800000 * (glb_FFT_SIZE/4096))  
  elif(glb_dfe_mode==2):
    glb_filter_tc_depth   = int(400000 * (glb_FFT_SIZE/4096))
  elif(glb_dfe_mode==3):
    glb_filter_tc_depth   = int(200000 * (glb_FFT_SIZE/4096))
  elif(glb_dfe_mode==4):
    glb_filter_tc_depth   = int(200000 * (glb_FFT_SIZE/4096))
    
  glb_adc0_dc_sub_const      = [adc0_dc_sub_real_const,adc0_dc_sub_imag_const]
  glb_adc1_dc_sub_const      = [adc1_dc_sub_real_const,adc1_dc_sub_imag_const]
  glb_adc2_dc_sub_const      = [adc2_dc_sub_real_const,adc2_dc_sub_imag_const]
  glb_adc3_dc_sub_const      = [adc3_dc_sub_real_const,adc3_dc_sub_imag_const]
  
  near_1 =  0.999969482421875
  near_0 =  3.0517578125e-05
  #mult_const_r  = [near_1]
  #mult_const_i1 = [near_0]
  #mult_const_i2 = [near_0]

  glb_adc0_iq_corr_const     = [adc0_mult_const_r,adc0_mult_const_i1,adc0_mult_const_i2]
  glb_adc1_iq_corr_const     = [adc1_mult_const_r,adc1_mult_const_i1,adc1_mult_const_i2]
  glb_adc2_iq_corr_const     = [adc2_mult_const_r,adc2_mult_const_i1,adc2_mult_const_i2]
  glb_adc3_iq_corr_const     = [adc3_mult_const_r,adc3_mult_const_i1,adc3_mult_const_i2]
  
  ##############################COMPRESSION RELATED CONFIG##########################
  glb_compression_scale0 = 0
  glb_compression_scale1 = 0
  glb_compression_scale2 = 16
  glb_compression_scale3 = 24

