import numpy as  np
import sys
import fft_settings
fft_settings.init()
twiddle_resolution = fft_settings.glb_twiddle_resolution
signal_resolution  = fft_settings.glb_signal_resolution
output_resolution  = fft_settings.glb_output_resolution 
gen_Testcase       = 0
coeff_scale        = fft_settings.glb_coeff_scale




def capture_testcase(FILE_INPUTS,FILE_COEFF,FILE_OUTPUTS,ip,coeff,op):
  for i in range(len(ip)):
    FILE_INPUTS.write("%s %s\n"%(np.binary_repr(int(np.real(ip[i])),signal_resolution),np.binary_repr(int(np.imag(ip[i])),signal_resolution)))
  for i in range(len(coeff)):
    FILE_COEFF.write("%s %s\n"%(np.binary_repr(int(np.real(coeff[i])),twiddle_resolution),np.binary_repr(int(np.imag(coeff[i])),twiddle_resolution)))
  for i in range(len(op)):
    FILE_OUTPUTS.write("%s\n%s\n"%(np.binary_repr(int(np.real(op[i])),signal_resolution),np.binary_repr(int(np.imag(op[i])),signal_resolution)))


def capture_re_im_testcase(IN_RE,IN_IM,ip,bit_Size):
  for i in range(len(ip)):
    IN_RE.write("%s\n"%(np.binary_repr(int(np.real(ip[i])),bit_Size)))
    IN_IM.write("%s\n"%(np.binary_repr(int(np.imag(ip[i])),bit_Size)))

def capture_reim_testcase(IN_REIM,ip,bit_Size):
  for i in range(len(ip)):
    IN_REIM.write("%s%s\n"%(np.binary_repr(int(np.imag(ip[i])),bit_Size),np.binary_repr(int(np.real(ip[i])),bit_Size)))

def capture_rtl_testcase(IN_REIM,ip,bit_Size):
  for i in range(len(ip)):
    IN_REIM.write("assign TWIDDLE[%d] = 64'b%s_%s;\n"%(i,np.binary_repr(int(np.imag(ip[i])),bit_Size),np.binary_repr(int(np.real(ip[i])),bit_Size)))

def fft_4414_radix4_unit (ip, coeff):
  tmp1=[0 for i in range(4)]
  tmp2=[0 for i in range(4)]
  tmp3=[0 for i in range(4)]
  tmp1[0] = ip[0]+ip[1]+ip[2]+ip[3]
  tmp1[1] = ip[0]-1j*ip[1]-ip[2]+1j*ip[3]
  tmp1[2] = ip[0]-ip[1]+ip[2]-ip[3]
  tmp1[3] = ip[0]+1j*ip[1]-ip[2]-1j*ip[3]
  tmp2[0] = tmp1[0]*(2**(twiddle_resolution-1))
  tmp2[1] = tmp1[1]*coeff[0]
  tmp2[2] = tmp1[2]*coeff[1]
  tmp2[3] = tmp1[3]*coeff[2]
  for i in range(4):
    tmp3[i] = tmp2[i] / (4*(2**(twiddle_resolution-1)))
        
  I=signal_resolution
  F=signal_resolution-I
  S=1
  op = quantize_int(tmp3,I,F,S)
  return op

def fft_4414_radix2_unit (ip, coeff):
  tmp1=[0 for i in range(2)]
  tmp2=[0 for i in range(2)]
  tmp3=[0 for i in range(2)]
  tmp1[0] = ip[0]+ip[1]
  tmp1[1] = ip[0]-ip[1]
  tmp2[0] = tmp1[0]*(2**(twiddle_resolution-1))
  tmp2[1] = tmp1[1]*coeff
  for i in range(2):
    tmp3[i] = tmp2[i] / (2*(2**(twiddle_resolution-1)))
  op=[0 for i in range(2)]
  I=signal_resolution
  F=signal_resolution-I
  S=1
  op = quantize_int(tmp3,I,F,S)
  return op


def fft_4414_radix4(ip) :
  sys.setrecursionlimit(90000)
  ip_len=len(ip)
  ip_len=int(ip_len)
  half_len=int(ip_len/2)
  quarter_len=ip_len/4
  quarter_len=np.int(quarter_len)
  stages=np.log2(ip_len)/2
  stages=np.int(stages)
  tmp_res=[[0 for i in range(ip_len)] for j in range(stages+1)]
  coeff=[0 for i in range(ip_len)]
  op      = [0 for i in range(ip_len)]
  for i in range(ip_len) :
    #j=radix4_reverse_bits(i,(2*stages))
    tmp_res[0][i]=ip[i]

  i = np.arange(0,ip_len,1)  
  tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
  I=1
  F = twiddle_resolution-I
  S=1
  coeff1 = quantize_int(tmp_coeff,I,F,S)  
  coeff = coeff1
  
  
  if(gen_Testcase==1):
      FILE_INPUTS  = open("./test_cases/radix4/golden_inSignal_bin.txt", "w")
      FILE_COEFF   = open("./test_cases/radix4/golden_inCoeff_bin.txt", "w") 
      FILE_OUTPUTS = open("./test_cases/radix4/golden_outputs_bin.txt", "w") 
      
  for i in range(stages):
    k=(4**(stages-i-1))
    l=0
    while(l<(ip_len-k)) :
      for j in range(k) :
        j1=j*(4**i)
        coeff0 = coeff[j1]
        coeff1 = coeff[2*j1]
        coeff2 = coeff[3*j1]
        [tmp_res[i+1][l+j], tmp_res[i+1][l+j+k], tmp_res[i+1][l+j+2*k], tmp_res[i+1][l+j+3*k]] = fft_4414_radix4_unit([tmp_res[i][l+j], tmp_res[i][l+j+k], tmp_res[i][l+j+2*k], tmp_res[i][l+j+3*k]], [coeff0, coeff1, coeff2])        
        if(gen_Testcase==1):
          capture_testcase(FILE_INPUTS,FILE_COEFF,FILE_OUTPUTS,[tmp_res[i][l+j], tmp_res[i][l+j+k], tmp_res[i][l+j+2*k], tmp_res[i][l+j+3*k]], [coeff0, coeff1, coeff2],[tmp_res[i+1][l+j], tmp_res[i+1][l+j+k], tmp_res[i+1][l+j+2*k], tmp_res[i+1][l+j+3*k]])            
      l=l+4*k
  
  if(gen_Testcase==1):
    FILE_STG1_1 =  open("./test_cases/fft_4414/golden_outputs_stg0_0_bin.txt", "w")
    FILE_STG1_2 =  open("./test_cases/fft_4414/golden_outputs_stg0_1_bin.txt", "w")
    FILE_STG1_3 =  open("./test_cases/fft_4414/golden_outputs_stg0_2_bin.txt", "w")
    FILE_STG1_4 =  open("./test_cases/fft_4414/golden_outputs_stg0_3_bin.txt", "w")
    if(ip_len==4096):
      capture_reim_testcase(FILE_STG1_1 ,tmp_res[1][0:1024]   ,output_resolution)
      capture_reim_testcase(FILE_STG1_2 ,tmp_res[1][1024:2048],output_resolution)
      capture_reim_testcase(FILE_STG1_3 ,tmp_res[1][2048:3072],output_resolution)
      capture_reim_testcase(FILE_STG1_4 ,tmp_res[1][3072:4096],output_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FILE_STG1_1 ,tmp_res[1][0:256]    ,output_resolution)
      capture_reim_testcase(FILE_STG1_2 ,tmp_res[1][256:512]  ,output_resolution)
      capture_reim_testcase(FILE_STG1_3 ,tmp_res[1][512:768]  ,output_resolution)
      capture_reim_testcase(FILE_STG1_4 ,tmp_res[1][768:1024] ,output_resolution)
    elif(ip_len==256):
      capture_reim_testcase(FILE_STG1_1 ,tmp_res[1][0:64]    ,output_resolution)
      capture_reim_testcase(FILE_STG1_2 ,tmp_res[1][64:128]  ,output_resolution)
      capture_reim_testcase(FILE_STG1_3 ,tmp_res[1][128:192] ,output_resolution)
      capture_reim_testcase(FILE_STG1_4 ,tmp_res[1][192:256] ,output_resolution)
    FILE_STG1_1.close()
    FILE_STG1_2.close()
    FILE_STG1_3.close()
    FILE_STG1_4.close()
    FILE_STG2_1 =  open("./test_cases/fft_4414/golden_outputs_stg1_0_bin.txt", "w")
    FILE_STG2_2 =  open("./test_cases/fft_4414/golden_outputs_stg1_1_bin.txt", "w")
    FILE_STG2_3 =  open("./test_cases/fft_4414/golden_outputs_stg1_2_bin.txt", "w")
    FILE_STG2_4 =  open("./test_cases/fft_4414/golden_outputs_stg1_3_bin.txt", "w")
    if(ip_len==4096):
      capture_reim_testcase(FILE_STG2_1 ,tmp_res[2][0:1024]   ,output_resolution)
      capture_reim_testcase(FILE_STG2_2 ,tmp_res[2][1024:2048],output_resolution)
      capture_reim_testcase(FILE_STG2_3 ,tmp_res[2][2048:3072],output_resolution)
      capture_reim_testcase(FILE_STG2_4 ,tmp_res[2][3072:4096],output_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FILE_STG2_1 ,tmp_res[2][0:256]    ,output_resolution)
      capture_reim_testcase(FILE_STG2_2 ,tmp_res[2][256:512]  ,output_resolution)
      capture_reim_testcase(FILE_STG2_3 ,tmp_res[2][512:768]  ,output_resolution)
      capture_reim_testcase(FILE_STG2_4 ,tmp_res[2][768:1024] ,output_resolution)
    elif(ip_len==256):
      capture_reim_testcase(FILE_STG2_1 ,tmp_res[2][0:64]    ,output_resolution)
      capture_reim_testcase(FILE_STG2_2 ,tmp_res[2][64:128]  ,output_resolution)
      capture_reim_testcase(FILE_STG2_3 ,tmp_res[2][128:192] ,output_resolution)
      capture_reim_testcase(FILE_STG2_4 ,tmp_res[2][192:256] ,output_resolution)
    FILE_STG2_1.close()
    FILE_STG2_2.close()
    FILE_STG2_3.close()
    FILE_STG2_4.close()
    FILE_STG3_1 =  open("./test_cases/fft_4414/golden_outputs_stg2_0_bin.txt", "w")
    FILE_STG3_2 =  open("./test_cases/fft_4414/golden_outputs_stg2_1_bin.txt", "w")
    FILE_STG3_3 =  open("./test_cases/fft_4414/golden_outputs_stg2_2_bin.txt", "w")
    FILE_STG3_4 =  open("./test_cases/fft_4414/golden_outputs_stg2_3_bin.txt", "w")
    if(ip_len==4096):
      capture_reim_testcase(FILE_STG3_1 ,tmp_res[3][0:1024]   ,output_resolution)
      capture_reim_testcase(FILE_STG3_2 ,tmp_res[3][1024:2048],output_resolution)
      capture_reim_testcase(FILE_STG3_3 ,tmp_res[3][2048:3072],output_resolution)
      capture_reim_testcase(FILE_STG3_4 ,tmp_res[3][3072:4096],output_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FILE_STG3_1 ,tmp_res[3][0:256]    ,output_resolution)
      capture_reim_testcase(FILE_STG3_2 ,tmp_res[3][256:512]  ,output_resolution)
      capture_reim_testcase(FILE_STG3_3 ,tmp_res[3][512:768]  ,output_resolution)
      capture_reim_testcase(FILE_STG3_4 ,tmp_res[3][768:1024] ,output_resolution)
    elif(ip_len==256):
      capture_reim_testcase(FILE_STG3_1 ,tmp_res[3][0:64]    ,output_resolution)
      capture_reim_testcase(FILE_STG3_2 ,tmp_res[3][64:128]  ,output_resolution)
      capture_reim_testcase(FILE_STG3_3 ,tmp_res[3][128:192] ,output_resolution)
      capture_reim_testcase(FILE_STG3_4 ,tmp_res[3][192:256] ,output_resolution)
    FILE_STG3_1.close()
    FILE_STG3_2.close()
    FILE_STG3_3.close()
    FILE_STG3_4.close()
    FILE_STG4_1 =  open("./test_cases/fft_4414/golden_outputs_stg3_0_bin.txt", "w")
    FILE_STG4_2 =  open("./test_cases/fft_4414/golden_outputs_stg3_1_bin.txt", "w")
    FILE_STG4_3 =  open("./test_cases/fft_4414/golden_outputs_stg3_2_bin.txt", "w")
    FILE_STG4_4 =  open("./test_cases/fft_4414/golden_outputs_stg3_3_bin.txt", "w")
    if(ip_len==4096):
      capture_reim_testcase(FILE_STG4_1 ,tmp_res[4][0:1024]   ,output_resolution)
      capture_reim_testcase(FILE_STG4_2 ,tmp_res[4][1024:2048],output_resolution)
      capture_reim_testcase(FILE_STG4_3 ,tmp_res[4][2048:3072],output_resolution)
      capture_reim_testcase(FILE_STG4_4 ,tmp_res[4][3072:4096],output_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FILE_STG4_1 ,tmp_res[4][0:256]    ,output_resolution)
      capture_reim_testcase(FILE_STG4_2 ,tmp_res[4][256:512]  ,output_resolution)
      capture_reim_testcase(FILE_STG4_3 ,tmp_res[4][512:768]  ,output_resolution)
      capture_reim_testcase(FILE_STG4_4 ,tmp_res[4][768:1024] ,output_resolution)
    FILE_STG4_1.close()
    FILE_STG4_2.close()
    FILE_STG4_3.close()
    FILE_STG4_4.close()
    FILE_STG5_1 =  open("./test_cases/fft_4414/golden_outputs_stg4_0_bin.txt", "w")
    FILE_STG5_2 =  open("./test_cases/fft_4414/golden_outputs_stg4_1_bin.txt", "w")
    FILE_STG5_3 =  open("./test_cases/fft_4414/golden_outputs_stg4_2_bin.txt", "w")
    FILE_STG5_4 =  open("./test_cases/fft_4414/golden_outputs_stg4_3_bin.txt", "w")
    if(ip_len==4096):
      capture_reim_testcase(FILE_STG5_1 ,tmp_res[5][0:1024]   ,output_resolution)
      capture_reim_testcase(FILE_STG5_2 ,tmp_res[5][1024:2048],output_resolution)
      capture_reim_testcase(FILE_STG5_3 ,tmp_res[5][2048:3072],output_resolution)
      capture_reim_testcase(FILE_STG5_4 ,tmp_res[5][3072:4096],output_resolution)
    FILE_STG5_1.close()
    FILE_STG5_2.close()
    FILE_STG5_3.close()
    FILE_STG5_4.close()

  for i in range(ip_len) :
    j=radix4_reverse_bits(i,(2*stages))
    op[i]=tmp_res[stages][j]
  
  if(gen_Testcase==1):
      FILE_INPUTS.close()
      FILE_COEFF.close()
      FILE_OUTPUTS.close()
      
  if(gen_Testcase==1):
    FD_FFT_INREIM   = open("./test_cases/fft_4414/golden_inputs_reim_bin.txt", "w")
    FD_FFT_INREIM1  = open("./test_cases/fft_4414/golden_inputs_reim0_bin.txt", "w")
    FD_FFT_INREIM2  = open("./test_cases/fft_4414/golden_inputs_reim1_bin.txt", "w")
    FD_FFT_INREIM3  = open("./test_cases/fft_4414/golden_inputs_reim2_bin.txt", "w")
    FD_FFT_INREIM4  = open("./test_cases/fft_4414/golden_inputs_reim3_bin.txt", "w")
    FD_FFT_COREIM   = open("./test_cases/fft_4414/golden_coeff_reim_bin.txt", "w")
    #FD_FFT_COREIM1   = open("./test_cases/fft_4414/golden_coeff_reim_firstquarter_bin.txt", "w")
    #FD_FFT_COREIM2   = open("./test_cases/fft_4414/golden_coeff_reim_firstquarter_even_bin.txt", "w")
    #FILE_RTL_ROM    = open("./test_cases/fft_4414/rtl_rom_imre_hex.txt", "w")
    FD_FFT_OUTREIM   = open("./test_cases/fft_4414/golden_outputs_reim_bin.txt", "w")
    FD_FFT_OUTREIM1  = open("./test_cases/fft_4414/golden_outputs_reim0_bin.txt", "w")
    FD_FFT_OUTREIM2  = open("./test_cases/fft_4414/golden_outputs_reim1_bin.txt", "w")
    FD_FFT_OUTREIM3  = open("./test_cases/fft_4414/golden_outputs_reim2_bin.txt", "w")
    FD_FFT_OUTREIM4  = open("./test_cases/fft_4414/golden_outputs_reim3_bin.txt", "w")
    capture_reim_testcase(FD_FFT_INREIM  ,ip,signal_resolution)
    if(ip_len==4096):
      capture_reim_testcase(FD_FFT_INREIM1 ,ip[0:1024]    ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM2 ,ip[1024:2048] ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM3 ,ip[2048:3072] ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM4 ,ip[3072:4096] ,signal_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FD_FFT_INREIM1 ,ip[0:256]     ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM2 ,ip[256:512]   ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM3 ,ip[512:768]   ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM4 ,ip[768:1024]  ,signal_resolution)
    elif(ip_len==256):
      capture_reim_testcase(FD_FFT_INREIM1 ,ip[0:64]    ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM2 ,ip[64:128]  ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM3 ,ip[128:192] ,signal_resolution)
      capture_reim_testcase(FD_FFT_INREIM4 ,ip[192:256] ,signal_resolution)
      
    capture_reim_testcase(FD_FFT_COREIM  ,coeff,twiddle_resolution)
    #capture_reim_testcase(FD_FFT_COREIM1  ,coeff[0:1024],twiddle_resolution)
    #capture_reim_testcase(FD_FFT_COREIM2  ,coeff[0:1024:2],twiddle_resolution)
    if(ip_len==4096):
      capture_reim_testcase(FD_FFT_OUTREIM  ,tmp_res[6],output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM1 ,tmp_res[6][0:1024]    ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM2 ,tmp_res[6][1024:2048] ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM3 ,tmp_res[6][2048:3072] ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM4 ,tmp_res[6][3072:4096] ,output_resolution)
    elif(ip_len==1024):
      capture_reim_testcase(FD_FFT_OUTREIM  ,tmp_res[5],output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM1 ,tmp_res[5][0:256]    ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM2 ,tmp_res[5][256:512]  ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM3 ,tmp_res[5][512:768]  ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM4 ,tmp_res[5][768:1024] ,output_resolution)
    elif(ip_len==256):
      capture_reim_testcase(FD_FFT_OUTREIM  ,tmp_res[4],output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM1 ,tmp_res[4][0:64]    ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM2 ,tmp_res[4][64:128]  ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM3 ,tmp_res[4][128:192] ,output_resolution)
      capture_reim_testcase(FD_FFT_OUTREIM4 ,tmp_res[4][192:256] ,output_resolution)
      
    FD_FFT_INREIM.close()
    FD_FFT_INREIM1.close()
    FD_FFT_INREIM2.close()
    FD_FFT_INREIM3.close()
    FD_FFT_INREIM4.close()
    FD_FFT_COREIM.close()
    #FD_FFT_COREIM1.close()
    #FD_FFT_COREIM2.close()
    FD_FFT_OUTREIM.close()
    FD_FFT_OUTREIM1.close()
    FD_FFT_OUTREIM2.close()
    FD_FFT_OUTREIM3.close()
    FD_FFT_OUTREIM4.close()
  return op

def fft_4414(ip) :
  sys.setrecursionlimit(90000)
  ip_len=int(len(ip))
  half_len=int(ip_len/2)
  ip_bit_width = int(np.log2(ip_len))
  ip_bit_width_odd = int(ip_bit_width%2)
  op              = [0 for i in range(ip_len)]
  if (ip_bit_width_odd == 0) :
    #print("input bit width is even")
    op=fft_4414_radix4(ip) 
  else :
    #print("input bit width is odd")
    stage1_even_fft = [0 for i in range(half_len)]	#This is used to generate even bins of final FFT using radix 4
    stage1_odd_fft  = [0 for i in range(half_len)]	#This is used to generate odd  bins of final FFT using radix 4
    even_fft        = [0 for i in range(half_len)]	
    odd_fft         = [0 for i in range(half_len)]	
    coeff           = [0 for i in range(half_len)]
    i = np.arange(0,half_len,1)  
    tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
    I=1
    F = twiddle_resolution-I
    S=1
    coeff1 = quantize_int(tmp_coeff,I,F,S)  
    coeff = coeff1 
    if(gen_Testcase==1):
      FILE_INPUTS  = open("./test_cases/radix2/golden_inSignal_bin.txt", "w")
      FILE_COEFF   = open("./test_cases/radix2/golden_inCoeff_bin.txt", "w") 
      FILE_OUTPUTS = open("./test_cases/radix2/golden_outputs_bin.txt", "w")

    for i in range(half_len) :
      [stage1_even_fft[i],stage1_odd_fft[i]] = fft_4414_radix2_unit([ip[i], ip[i+half_len]], coeff[i])
      if(gen_Testcase==1):
         capture_testcase(FILE_INPUTS,FILE_COEFF,FILE_OUTPUTS,[ip[i], ip[i+half_len]], [coeff[i]],[stage1_even_fft[i],stage1_odd_fft[i]])   
    if(gen_Testcase==1):
      FILE_INPUTS.close()
      FILE_COEFF.close()
      FILE_OUTPUTS.close()
      
    if(gen_Testcase==1):
      FILE_R2_EVEN  = open("./test_cases/fft_4414/golden_radix2_even_out.txt", "w")
      FILE_R2_ODD   = open("./test_cases/fft_4414/golden_radix2_odd_out.txt", "w") 
      capture_reim_testcase(FILE_R2_EVEN  ,stage1_even_fft,output_resolution)
      capture_reim_testcase(FILE_R2_ODD   ,stage1_odd_fft ,output_resolution)
      FILE_R2_EVEN.close()
      FILE_R2_ODD.close()
      
    op_even = fft_4414_radix4(stage1_even_fft)
    op_odd  = fft_4414_radix4(stage1_odd_fft)
    
    if(gen_Testcase==1):
      FILE_R4_EVEN  = open("./test_cases/fft_4414/golden_radix4_even_out.txt", "w")
      FILE_R4_ODD   = open("./test_cases/fft_4414/golden_radix4_odd_out.txt", "w") 
      capture_reim_testcase(FILE_R4_EVEN  ,op_even,output_resolution)
      capture_reim_testcase(FILE_R4_ODD   ,op_odd ,output_resolution)
      FILE_R4_EVEN.close()
      FILE_R4_ODD.close()
      
    for i in range(half_len) :
      op[2*i]=op_even[i]
      op[2*i+1]=op_odd[i]

  if(output_resolution < signal_resolution) :
    for i in range(ip_len):
      op[i] = op[i]/(2**(signal_resolution-output_resolution))
    I=output_resolution
    F=output_resolution-I
    S=1
    op = quantize_int(op,I,F,S)
  return op

def fft_radix2_unit (ip, coeff):
  tmp1 = ip[1]*coeff
  tmp2=[0 for i in range(2)]
  tmp2[0] = ip[0]+tmp1
  tmp2[1] = ip[0]-tmp1
  op=[0 for i in range(2)]
  I=2
  F=signal_resolution-I
  S=1
  op = (quantize_int(tmp2,I,F,S))/(2**(F+1))
  return op

def fft_radix2_dif_unit (ip, coeff):
  tmp1=[0 for i in range(2)]
  tmp2=[0 for i in range(2)]
  tmp1[0] = ip[0]+ip[1]
  tmp1[1] = ip[0]-ip[1]
  tmp2[0] = tmp1[0]
  tmp2[1] = tmp1[1]*coeff
  op=[0 for i in range(2)]
  I=2
  F=signal_resolution-I
  S=1
  op = (quantize_int(tmp2,I,F,S))/(2**(F+1))
  return op

def fft_radix4_unit (ip, coeff):
  tmp1=[0 for i in range(4)]
  tmp2=[0 for i in range(4)]
  tmp1[0] = ip[0]
  tmp1[1] = ip[1]*coeff[0]
  tmp1[2] = ip[2]*coeff[1]
  tmp1[3] = ip[3]*coeff[2]
  tmp2[0] = tmp1[0]+tmp1[1]+tmp1[2]+tmp1[3]
  tmp2[1] = tmp1[0]-1j*tmp1[1]-tmp1[2]+1j*tmp1[3]
  tmp2[2] = tmp1[0]-tmp1[1]+tmp1[2]-tmp1[3]
  tmp2[3] = tmp1[0]+1j*tmp1[1]-tmp1[2]-1j*tmp1[3]
  I=3
  F=signal_resolution-I
  S=1
  op = (quantize_int(tmp2,I,F,S))/(2**(signal_resolution-1))
  return op

def fft_radix4_dif_unit (ip, coeff):
  tmp1=[0 for i in range(4)]
  tmp2=[0 for i in range(4)]
  tmp1[0] = ip[0]+ip[1]+ip[2]+ip[3]
  tmp1[1] = ip[0]-1j*ip[1]-ip[2]+1j*ip[3]
  tmp1[2] = ip[0]-ip[1]+ip[2]-ip[3]
  tmp1[3] = ip[0]+1j*ip[1]-ip[2]-1j*ip[3]
  tmp2[0] = tmp1[0]
  tmp2[1] = tmp1[1]*coeff[0]
  tmp2[2] = tmp1[2]*coeff[1]
  tmp2[3] = tmp1[3]*coeff[2]
  I=3
  F=signal_resolution-I
  S=1
  op = (quantize_int(tmp2,I,F,S))/(2**(signal_resolution-1))
  return op

def fft_radix2(ip) :
  sys.setrecursionlimit(90000)
  ip_len=len(ip)
  ip_len=np.int(ip_len)
  half_len=ip_len/2
  half_len=np.int(half_len)
  stages=np.log2(ip_len)
  stages=np.int(stages)
  tmp_res=[[10 for i in range(ip_len)] for j in range(stages+1)]
  coeff=[0 for i in range(half_len)]
  twiddle=[[0 for i in range(half_len)] for j in range(stages)]
  coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
  for i in range(ip_len) :
    j=reverseBits(i,stages)
    tmp_res[0][i]=ip[j]
  i  = np.arange(0,half_len,1)  
  tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
  I=1
  F = twiddle_resolution-I
  S=1
  coeff1 = quantize_int(tmp_coeff,I,F,S)  
  coeff = coeff1/(2**F)

  for i in range(stages):
    k=0
    for j in range(half_len) :
      twiddle[i][j] = coeff[k]
      k=k+2**(stages-1-i)
      if (k==half_len) :
        k=0
      elif (k > half_len) :
        print("Error")

  for i in range(stages):
    k=(2**i)
    l=0
    while(l<(ip_len-k)) :
      for j in range(k) :
        [tmp_res[i+1][l+j], tmp_res[i+1][l+j+k]] = fft_radix2_unit([tmp_res[i][l+j], tmp_res[i][l+j+k]], twiddle[i][j])
      l=l+2*k
    

  for i in range(stages):
    for j in range(ip_len) :
      if (tmp_res[i][j] < -1) | (tmp_res[i][j] >= 1) :
        print("Error",tmp_res[i][j], i, j)

  I=1
  F=output_resolution-I
  S=1
  op = (quantize_int(tmp_res[stages],I,F,S))/(2**(output_resolution-1))
  return op

def fft_radix4(ip) :
  sys.setrecursionlimit(90000)
  ip_len=len(ip)
  ip_len=np.int(ip_len)
  quarter_len=ip_len/4
  quarter_len=np.int(quarter_len)
  stages=np.log2(ip_len)/2
  stages=np.int(stages)
  tmp_res=[[0 for i in range(ip_len)] for j in range(stages+1)]
  coeff=[0 for i in range(ip_len)]
  twiddle=[[0 for i in range(ip_len)] for j in range(stages)]
  coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
  for i in range(ip_len) :
    j=radix4_reverse_bits(i,(2*stages))
    tmp_res[0][i]=ip[j]

  i = np.arange(0,ip_len,1)  
  tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
  I=1
  F = twiddle_resolution-I
  S=1
  coeff1 = quantize_int(tmp_coeff,I,F,S)  
  coeff = coeff1/(2**F)

  for i in range(stages):
    k=(4**i)
    l=0
    while(l<(ip_len-k)) :
      for j in range(k) :
        j1=j*(4**(stages-i-1))
        coeff0 = coeff[j1]
        coeff1 = coeff[2*j1]
        coeff2 = coeff[3*j1]
        [tmp_res[i+1][l+j], tmp_res[i+1][l+j+k], tmp_res[i+1][l+j+2*k], tmp_res[i+1][l+j+3*k]] = fft_radix4_unit([tmp_res[i][l+j], tmp_res[i][l+j+k], tmp_res[i][l+j+2*k], tmp_res[i][l+j+3*k]], [coeff0, coeff1, coeff2])
      l=l+4*k
    

  for i in range(stages):
    for j in range(ip_len) :
      if (tmp_res[i][j] < -1) | (tmp_res[i][j] >= 1) :
        print("Error",tmp_res[i][j], i, j)

  return tmp_res[stages]

def fft_radix4_dif(ip) :
  sys.setrecursionlimit(90000)
  ip_len=len(ip)
  ip_len=np.int(ip_len)
  quarter_len=ip_len/4
  quarter_len=np.int(quarter_len)
  stages=np.log2(ip_len)/2
  stages=np.int(stages)
  tmp_res=[[0 for i in range(ip_len)] for j in range(stages+1)]
  coeff=[0 for i in range(ip_len)]
  op      = [0 for i in range(ip_len)]
  coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
  for i in range(ip_len) :
    #j=radix4_reverse_bits(i,(2*stages))
    tmp_res[0][i]=ip[i]

  i = np.arange(0,ip_len,1)  
  tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
  I=1
  F = twiddle_resolution-I
  S=1
  coeff1 = quantize_int(tmp_coeff,I,F,S)  
  coeff = coeff1/(2**F)

  for i in range(stages):
    k=(4**(stages-i-1))
    l=0
    while(l<(ip_len-k)) :
      for j in range(k) :
        j1=j*(4**i)
        coeff0 = coeff[j1]
        coeff1 = coeff[2*j1]
        coeff2 = coeff[3*j1]
        [tmp_res[i+1][l+j], tmp_res[i+1][l+j+k], tmp_res[i+1][l+j+2*k], tmp_res[i+1][l+j+3*k]] = fft_radix4_dif_unit([tmp_res[i][l+j], tmp_res[i][l+j+k], tmp_res[i][l+j+2*k], tmp_res[i][l+j+3*k]], [coeff0, coeff1, coeff2])
      l=l+4*k
    

  for i in range(stages):
    for j in range(ip_len) :
      if (tmp_res[i][j] < -1) | (tmp_res[i][j] >= 1) :
        print("Error",tmp_res[i][j], i, j)

  for i in range(ip_len) :
    j=radix4_reverse_bits(i,(2*stages))
    op[i]=tmp_res[stages][j]

  return op

def fft_radix4_wrapper(ip) :
  sys.setrecursionlimit(90000)
  ip_len=int(len(ip))
  half_len=int(ip_len/2)
  #print("input size is", ip_len)
  ip_bit_width = np.log2(ip_len)
  ip_bit_width_odd = int(ip_bit_width%2)
  if (ip_bit_width_odd == 0) :
    #print("input bit width is even")
    op=fft_radix4(ip) 
  else :
    #print("input bit width is odd")
    ip_even = ip[0::2]
    ip_odd  = ip[1::2]
    op      = [0 for i in range(ip_len)]
    coeff   = [0 for i in range(half_len)]
    coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
    i = np.arange(0,half_len,1)  
    tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
    I=1
    F = twiddle_resolution-I
    S=1
    coeff1 = quantize_int(tmp_coeff,I,F,S)  
    coeff = coeff1/(2**F)

    op_even = fft_radix4(ip_even)
    op_odd  = fft_radix4(ip_odd)
    for i in range(half_len) :
      [op[i],op[i+half_len]] = fft_radix2_unit([op_even[i], op_odd[i]], coeff[i])

  I=1
  F=output_resolution-I
  S=1
  op = (quantize_int(op,I,F,S))/(2**(output_resolution-1))
  return op


def fft_radix4_dif_dit_wrapper(ip) :
  sys.setrecursionlimit(90000)
  ip_len=int(len(ip))
  half_len=int(ip_len/2)
  #print("input size is", ip_len)
  ip_bit_width = np.log2(ip_len)
  ip_bit_width_odd = int(ip_bit_width%2)
  if (ip_bit_width_odd == 0) :
    #print("input bit width is even")
    op=fft_radix4(ip) 
  else :
    #print("input bit width is odd")
    stage1_even_fft = [0 for i in range(half_len)]	#This is used to generate even bins of final FFT using radix 4
    stage1_odd_fft  = [0 for i in range(half_len)]	#This is used to generate odd  bins of final FFT using radix 4
    even_fft        = [0 for i in range(half_len)]	
    odd_fft         = [0 for i in range(half_len)]	
    op              = [0 for i in range(ip_len)]
    coeff           = [0 for i in range(half_len)]
    coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
    i = np.arange(0,half_len,1)  
    tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
    I=1
    F = twiddle_resolution-I
    S=1
    coeff1 = quantize_int(tmp_coeff,I,F,S)  
    coeff = coeff1/(2**F)
    for i in range(half_len) :
      [stage1_even_fft[i],stage1_odd_fft[i]] = fft_radix2_dif_unit([ip[i], ip[i+half_len]], coeff[i])

    op_even = fft_radix4(stage1_even_fft)
    op_odd  = fft_radix4(stage1_odd_fft)
    for i in range(half_len) :
      op[2*i] = op_even[i]
      op[2*i+1] = op_odd[i]
  if(output_resolution < signal_resolution) :
    I=1
    F=output_resolution-I
    S=1
    op = (quantize_int(op,I,F,S))/(2**(output_resolution-1))
  return op


def fft_radix4_dif_wrapper(ip) :
  sys.setrecursionlimit(90000)
  ip_len=int(len(ip))
  half_len=int(ip_len/2)
  #print("input size is", ip_len)
  ip_bit_width = int(np.log2(ip_len))
  ip_bit_width_odd = int(ip_bit_width%2)
  op              = [0 for i in range(ip_len)]
  if (ip_bit_width_odd == 0) :
    #print("input bit width is even")
    op=fft_radix4_dif(ip) 
  else :
    #print("input bit width is odd")
    stage1_even_fft = [0 for i in range(half_len)]	#This is used to generate even bins of final FFT using radix 4
    stage1_odd_fft  = [0 for i in range(half_len)]	#This is used to generate odd  bins of final FFT using radix 4
    even_fft        = [0 for i in range(half_len)]	
    odd_fft         = [0 for i in range(half_len)]	
    coeff           = [0 for i in range(half_len)]
    coeff_scale=0.9999999997671694   #0xFFFFFFFF*1.0/0x100000000
    i = np.arange(0,half_len,1)  
    tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/ip_len) - 1j*np.sin(2*np.pi*i/ip_len))
    I=1
    F = twiddle_resolution-I
    S=1
    coeff1 = quantize_int(tmp_coeff,I,F,S)  
    coeff = coeff1/(2**F)
    for i in range(half_len) :
      [stage1_even_fft[i],stage1_odd_fft[i]] = fft_radix2_dif_unit([ip[i], ip[i+half_len]], coeff[i])

    op_even = fft_radix4_dif(stage1_even_fft)
    op_odd  = fft_radix4_dif(stage1_odd_fft)
    for i in range(half_len) :
      op[2*i]=op_even[i]
      op[2*i+1]=op_odd[i]

  if(output_resolution < signal_resolution) :
    I=1
    F=output_resolution-I
    S=1
    op = (quantize_int(op,I,F,S))/(2**(output_resolution-1))
  return op


def reverseBits(num,bitSize): 
  
     # convert number into binary representation 
     # output will be like bin(10) = '0b10101' 
     binary = bin(num) 
  
     # skip first two characters of binary 
     # representation string and reverse 
     # remaining string and then append zeros 
     # after it. binary[-1:1:-1]  --> start 
     # from last character and reverse it until 
     # second last character from left 
     reverse = binary[-1:1:-1] 
     reverse = reverse + (bitSize - len(reverse))*'0'
     reverse_dec = int(reverse,2)
     return reverse_dec

def radix4_reverse_bits(num,bitSize):
  bitSizeBy2=int(bitSize/2)
  a=[0 for i in range(bitSizeBy2)]
  b=num
  op=0
  for i in range(bitSizeBy2):
    c=b&0x3
    e=(bitSize-2*(i+1))
    d=c<<e
    #d=c<<2
    b=b>>2
    op=op+d
  op=int(op)
  return op  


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
#    y[i]=np.floor(x[i]+0.5)
#  return y
def my_round(x):
  y=np.floor(x+0.5)
  return y