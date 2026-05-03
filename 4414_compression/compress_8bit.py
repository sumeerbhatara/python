from __future__ import print_function
import cordic
import log_compress
import inverse_cordic
import antilog_decompress


def compress_8bit_fn(real_32bit, img_32bit):

#The following code is used for sign extension so that the values are taken as signed integers

    #if(real_32bit & 0x80000000):
    #    real_32bit = -0x100000000 + real_32bit
        
    #if(img_32bit & 0x80000000):
    #    img_32bit = -0x100000000 + img_32bit
        
    mag_29bit, phase_8bit = cordic.cordic_fn(real_32bit, img_32bit)
    log2_8bit = log_compress.log_compress_fn(mag_29bit) 
    
    return log2_8bit, phase_8bit

def decompress_8bit_fn(decompress_in_mag, decompress_in_phase):
    
    decompress_in_mag29 = antilog_decompress.antilog_fn(decompress_in_mag)
    Real_out, Img_out = inverse_cordic.inv_cordic_fn(decompress_in_mag29, decompress_in_phase)
    #print ("New complex number 0x%x + j0x%x" % ((Real_out), (Img_out)) )
    return Real_out, Img_out
