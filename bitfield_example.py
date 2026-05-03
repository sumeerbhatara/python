# -*- coding: utf-8 -*-
"""
Created on Sun Nov 15 23:47:25 2020

@author: Steradian
"""
import bitstruct
import numpy as np

cf = bitstruct.compile('u8u7u11u11u13u13u1')

x_1 = -12.5
y_1 = 34
vx_1 = 25
vy_1 = 15
obj_len = 3

pos_resolution = 0.128
speed_resolution = 0.1

x_point = 4096 + int(x_1/pos_resolution)
y_point = 4096 + int(y_1/pos_resolution)
speed_x = 1024 + int(vx_1/speed_resolution)
speed_y = 1024 + int(vy_1/speed_resolution)
obj_len = obj_len

objData = cf.pack(0, obj_len, speed_y, speed_x, y_point, x_point, 0)

marker = 0xB22B
checksum = 0
timestamp = 0
frameCounter = 0

for i in np.arange(8):
    checksum += objData[i]

checksum += marker
checksum += timestamp
checksum += frameCounter

checkSum = checksum & 0xFF
