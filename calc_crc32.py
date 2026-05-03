# -*- coding: utf-8 -*-
"""
Created on Fri Oct 30 21:03:39 2020

@author: Steradian
"""
import zlib
import numpy as np

fpath = r"D:\DriveData2\ABF_500M_Output"
buffersize = 65536

for i in np.arange(400):

    folder = np.int(i / 50)
    frame = i

    with open(fpath + '\\' + str(folder) + '\Radar_Data_' + str(frame) + '.bin', 'rb') as afile:
        buffr = afile.read(buffersize)
        crcvalue = 0
        while len(buffr) > 0:
            crcvalue = zlib.crc32(buffr, crcvalue)
            buffr = afile.read(buffersize)

    print('Frame {0:3d} 0x{1:08x}'.format(frame, crcvalue & 0xFFFFFFFF))

