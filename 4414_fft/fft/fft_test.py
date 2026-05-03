import numpy as np
import matplotlib.pyplot as plt
from FixedPtLibrary import quantize_asym_int
import fft_filter as ft
import fft_settings
plt.close('all')
gen_Testcase       = fft_settings.glb_gen_Testcase
fft_settings.init()
Numsamp		 = fft_settings.glb_Numsamp
input_resolution = fft_settings.glb_input_resolution
window_resolution= fft_settings.glb_window_resolution
fft_type         = fft_settings.glb_fft_type
signal_resolution  = fft_settings.glb_signal_resolution
random_input    = fft_settings.glb_random_input
signal_bin1 = (Numsamp/256)+0.123
signal_bin2 = (Numsamp/16)+0.123
signal_bin3 = (Numsamp/2)+(Numsamp/8)
signal_bin4 = (Numsamp/2)+(Numsamp/4)
bin_spread=100
FFT_average_cycles=1
bin_spread_by2=bin_spread/2
t = np.arange(0,Numsamp)
#FFT_out = [0 [for i in range(FFT_average_cycles) []
FFT_array=(np.random.randn(FFT_average_cycles, Numsamp) * 0).astype(complex)
Fs = 1
Freq1 = signal_bin1*Fs/Numsamp #0.1 # this should be less than Fs/2
Freq2= signal_bin2*Fs/Numsamp #0.1 # this should be less than Fs/2
Freq3 = signal_bin3*Fs/Numsamp #0.1 # this should be less than Fs/2
Freq4= signal_bin4*Fs/Numsamp #0.1 # this should be less than Fs/2
if(gen_Testcase==1):
  FILE_SIG_INPUTS_REAL = open("./test_cases/fft_top/golden_inSignal_i.txt", "w")
  FILE_SIG_INPUTS_IMAG = open("./test_cases/fft_top/golden_inSignal_q.txt", "w")
  FILE_WINDOW_R        = open("./test_cases/fft_top/golden_fft_window.txt", "w")
An = 10**(-80/20)
signal_nonoise1 = (np.cos(2*np.pi*Freq1*t/Fs) + 0.9j*np.sin(2*np.pi*Freq1*t/Fs))
signal_nonoise2 = (np.cos(2*np.pi*Freq2*t/Fs) + 0.9j*np.sin(2*np.pi*Freq2*t/Fs))
signal_nonoise3 = (np.cos(2*np.pi*Freq3*t/Fs) + 0.9j*np.sin(2*np.pi*Freq3*t/Fs))
signal_nonoise4 = (np.cos(2*np.pi*Freq4*t/Fs) + 0.9j*np.sin(2*np.pi*Freq4*t/Fs))
for i in range(FFT_average_cycles):
  np.random.seed(i*10)
  A0= 0.532
  A1 = (1.0 + 0.01*np.random.randn(1))/1	#0dBc
  A2 = (1.0 + 0.01*np.random.randn(1))/4	#-12dBc
  A3 = (1.0 + 0.01*np.random.randn(1))/256	#-48dBc
  A4 = (1.0 + 0.01*np.random.randn(1))/65536	#-96dBc

  signal_nonoise = A0+(A1*signal_nonoise1 + A2*signal_nonoise2 + A3*signal_nonoise3 + A4*signal_nonoise4)
  signal_nonoise = signal_nonoise/np.max(signal_nonoise)
  Noise = An*(np.random.randn(Numsamp)+1j*np.random.randn(Numsamp))
  I = 1
  F = input_resolution-I
  S = 1
  signal = signal_nonoise  + Noise
  signal_qt = ft.quantize_int(signal,I,F,S)/(2**F)  #This will give 2dB better SNR than below quantisation
  #signal_qt = signal
  #signal_qt = ft.quantize_int(signal,I,F,S)/(2**F)
  signal_qt_int = ft.quantize_int(signal,I,F,S)
  if(gen_Testcase==1):
    ft.capture_re_im_testcase(FILE_SIG_INPUTS_REAL,FILE_SIG_INPUTS_IMAG,signal_qt_int,input_resolution)
  
  #near_1 = 1
  #near_0 = 0  
  near_1 =  0.999969482421875
  near_0 =  3.0517578125e-05
  mult_const_r  = [0.9]
  mult_const_i1 = [near_0]
  mult_const_i2 = [near_1]
  I = 1
  F = input_resolution-I
  S = 1
  mult_const_r_qt_int  =  ft.quantize_int(mult_const_r,I,F,S)
  mult_const_i1_qt_int =  ft.quantize_int(mult_const_i1,I,F,S)
  mult_const_i2_qt_int =  ft.quantize_int(mult_const_i2,I,F,S)
  
  signal_mult_out_temp = ((np.real(signal_qt_int)*mult_const_r_qt_int) + (np.imag(signal_qt_int) * mult_const_i1_qt_int)) + 1j*(np.imag(signal_qt_int) * mult_const_i2_qt_int)
  signal_mult_out = signal_mult_out_temp.copy()
  signal_mult_out = signal_mult_out /(2**(input_resolution-1))
  I = input_resolution
  F = input_resolution-I
  S = 1
  signal_mult_out_int = ft.quantize_int(signal_mult_out,I,F,S)
    
  blackman_w = np.blackman(Numsamp)
  I = 1
  F = window_resolution-I
  S = 1
  blackman_w_qt = ft.quantize_int(blackman_w,I,F,S)/(2**F)
  
  blackman_w_qt_int =  ft.quantize_int(blackman_w,I,F,S)
  
  #ft.capture_re_im_testcase(FILE_WINDOW_R,FILE_WINDOW_I,blackman_w_qt_int[0:2048],window_resolution)
  if(gen_Testcase==1):
    for j in range(len(blackman_w_qt_int[0:2048])):
      FILE_WINDOW_R.write("%s\n"%(np.binary_repr(int(np.real(blackman_w_qt_int[j])),window_resolution)[1:]))
  
  #blackman_w_qt = blackman_w
#  signal_qt_w1 = blackman_w_qt*signal_qt
#  I = 1
#  F = signal_resolution-I
#  S = 1
#  signal_qt_w_int = signal_qt_w1
  
  
  #signal_qt_w_int = blackman_w_qt_int*signal_qt_int
  signal_qt_w_int = signal_mult_out_int*blackman_w_qt_int
  signal_qt_w_int = signal_qt_w_int / 2**(window_resolution-input_resolution)
  I = signal_resolution
  F = signal_resolution-I
  S = 1
  if(random_input==1):
      signal_qt_w = np.asarray([0+0j for j in range(Numsamp)])
      for j in range(Numsamp):
        signal_qt_w[j] = np.random.randint(-2**(signal_resolution-1),(2**(signal_resolution-1))-1) + 1j* np.random.randint(-2**(signal_resolution-1),(2**(signal_resolution-1))-1)
  elif(fft_type==1) :
      signal_qt_w = ft.quantize_int(signal_qt_w_int,I,F,S)
  else :
      signal_qt_w = quantize_asym_int(signal_qt_w_int,I,F,S)/(2**F)
  #signal_qt_w = quantize_asym_int(signal_qt_w1,I,F,S)
  #signal_qt_w = signal_qt
  #plt.figure(figsize=(8,8))
  #plt.plot(t, np.real(signal_qt_w), 'b-', linewidth=2, label='real part')
  #plt.legend()
  #plt.xlabel('sample number')
  #plt.ylabel('value')
  #plt.grid(True)
  #
  #plt.figure(figsize=(8,8))
  #plt.plot(t, np.imag(signal_qt_w), 'r-', linewidth=2, label='imag part')
  #plt.legend()
  #plt.xlabel('sample number')
  #plt.ylabel('value')
  #plt.grid(True)
  
  
  if(fft_type==0) :
    FFT_array[i] = np.fft.fft(signal_qt_w) # fft computing and normalization
  elif(fft_type==1) :
    FFT_array[i]=ft.fft_4414(signal_qt_w)
  elif(fft_type==2) :
    FFT_array[i]=ft.fft_radix4_dif_wrapper(signal_qt_w)
  elif(fft_type==3) :
    FFT_array[i]=ft.fft_radix4_wrapper(signal_qt_w)
  elif(fft_type==4) :
    FFT_out=ft.fft_radix2(signal_qt_w)
  elif(fft_type==4) :
    FFT_array[i]=ft.fft_radix4_dif_dit_wrapper(signal_qt_w)

FFT_out = np.sum(FFT_array, axis=0)
FFT_out = np.round(FFT_out/2**0)
f16_frac_width = 31
FFT_out_f16_real = np.real(FFT_out/2**f16_frac_width).astype('f2')
FFT_out_f16_imag = np.imag(FFT_out/2**f16_frac_width).astype('f2')
FFT_out_f16 =  (FFT_out_f16_real + 1j*FFT_out_f16_imag)

eps = 1e-18
FFT_abs = (np.abs(FFT_out)**2) + eps
FFT_abs = FFT_abs/np.max(FFT_abs)
plt.figure()
plt.plot(t, 10*np.log10(FFT_abs), linewidth=2, color='r', label='MagSpec')
plt.legend()
plt.grid(True)
plt.xlabel('Bin Value')
plt.ylabel('dB')
plt.title('Fixed 32bit MagSpec')

FFT_f16_abs = (np.abs(FFT_out_f16)**2) + eps
FFT_f16_abs = FFT_f16_abs/np.max(FFT_f16_abs)
plt.figure()
plt.plot(t, 10*np.log10(FFT_f16_abs), linewidth=2, color='r', label='MagSpec')
plt.legend()
plt.grid(True)
plt.xlabel('Bin Value')
plt.ylabel('dB')
plt.title('Floating Half Precision MagSpec')


signal_bins = np.arange(signal_bin1-bin_spread_by2,signal_bin1+bin_spread_by2).astype('int')
noise_bins = np.hstack((np.arange(1, signal_bin1-bin_spread_by2), np.arange(signal_bin1+bin_spread_by2, Numsamp))).astype('int')
sigPow = np.sum(FFT_abs[[signal_bins]])
noisePow = np.sum(FFT_abs[[noise_bins]])
SNR_measured = 10*np.log10(sigPow/noisePow)
print('Integrated SNR at op of FFT is :', SNR_measured, ' dB')
SNRperBin = 10*np.log10(sigPow/(noisePow/noise_bins.shape[0]))
print('SNR/bin :', SNRperBin, ' dB')

if(gen_Testcase==1):
  FILE_SIG_INPUTS_REAL.close()
  FILE_SIG_INPUTS_IMAG.close()
  FILE_WINDOW_R.close()


plt.show()


