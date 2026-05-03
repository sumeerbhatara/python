##############################################################################
#  Copyright 2023 Renesas ELectronics Limited.                               #
#  All rights reserved. DO NOT REDISTRIBUTE.                                 #
#                                                                            #
#  Redistribution and use in source and binary forms, with or without        #
#  modification, are permitted provided that the following conditions are    #
#  met:                                                                      #
#    * Redistributions of source code must retain the above copyright        #
#      notice, this list of conditions and the following disclaimer.         #
#    * Redistributions in binary form must reproduce the above copyright     #
#      notice, this list of conditions and the following disclaimer in the   #
#      documentation and/or other materials provided with the distribution.  #
#    * Neither the name of Steradian Semiconductors Private Limited nor the  #
#      names of its contributors may be used to endorse or promote products  #
#      derived from this software without specific prior written permission. #
#                                                                            #
#  THIS SOFTWARE IS PROVIDED BY STERADIAN SEMICONDUCTORS PRIVATE LIMITED AND #
#  CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT#
#  NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR #
#  A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL STERADIAN          #
#  SEMICONDUCTORS PRIVATE LIMITED AND CONTRIBUTORS BE LIABLE FOR ANY         #
#  DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES#
#  (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR        #
#  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)        #
#  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT,       #
#  STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING     #
#  IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE        #
#  POSSIBILITY OF SUCH DAMAGE.                                               #
#                                                                            #
##############################################################################

import numpy as np

MagLUT = np.zeros(256)
PhxLin = np.zeros(256) + 1j*np.zeros(256)

def gen_mag_phase_lut():
    UInt = np.arange(256,dtype='float32')
    PhaLin = UInt*(2*np.pi/255.0)-np.pi

    # Create a LUT for phase exp(-1j*theta*(2*pi/255 - pi))
    PhxLin = np.exp(-1j*PhaLin).astype('complex64')
    Intl = np.arange(256,dtype='int32')

    shift = Intl >> 3
    mantissa = Intl & 7

	# Create a LUT of values 2**(np.arange(8)/8) - 1
    # Magnitude is (2**exp) * 2**(mantissa/8) + 14 where 14 is a normalizing
	# factor

    magMantissaLut = np.array([0.0, 0.09050773, 0.18920712, 0.29683955, 0.41421356, 0.54221083, 0.68179283, 0.83400809])

    sfactinit = 1/(2**31-1)
    MagLUTx = (((1 + magMantissaLut[mantissa]) * (2**shift)) + 14)*sfactinit

    MagLUT = (MagLUTx).astype('float32')

    return MagLUT, PhxLin


MagLUT, PhxLin = gen_mag_phase_lut()

def decompression_8bit(data):

    MagInt = data & 0xFF
    PhaInt = (data >> 8) & 0xFF

    #print('data = {}, MagInt = {}, PhaInt = {}, MagVal = {}, PhaVal = {}'.
    #      format(data, MagInt, PhaInt, MagLUT[MagInt], PhxLin[PhaInt]))

    #mag = (2**(MagInt>>3) * 2**((MagInt & 7)/8) + 14) * 1/(2**31 - 1)

    # decompressed data = Mag * exp(-1j*theta*(2*pi/255 - pi))

    x = MagLUT[MagInt]*PhxLin[PhaInt]

    return x

data = np.loadtxt('samples_512_dfepatternmode_compression4.txt', dtype='int')

nsamples = data.shape[0]

decomp_data = np.zeros(nsamples) + 1j*np.zeros(nsamples)

for k in np.arange(10):

    x = decompression_8bit(data[k])

    decomp_data[k] = x

    print('Real = {}, Imag = {}'.format(np.real(x), np.imag(x)))
