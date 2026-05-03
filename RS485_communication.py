"""
Created on Thu Nov 19 15:47:51 2020

@author: Steradian
"""
import serial
import bitstruct
import numpy as np


def rs485_init(comNum, baudrate, bytesize, parity, stopbits):

    comPort = serial.Serial(comNum)
    comPort.baudrate = int(baudrate)
    comPort.bytesize = int(bytesize)
    comPort.parity = parity
    comPort.stopbits = int(stopbits)

    return comPort


def rs485_packet_format_init():

    cf_obj = bitstruct.compile('u8u7u11u11u13u13u1')

    cf_cmd = bitstruct.compile('u16u8u16u8r64')

    return cf_obj, cf_cmd


def compute_checksum(objData, marker, timestamp, frameCounter):

    checksum = 0

    for i in np.arange(8):
        checksum += objData[i]

    checksum += marker
    checksum += timestamp
    checksum += frameCounter

    checksum = checksum & 0xFF

    return checksum


def send_cluster_data_rs485(cf_obj, cf_cmd, comPort, marker, timestamp,
                            frameCounter, clusterData, numClusters):

    pos_resolution = 0.128
    speed_resolution = 0.1

    for i in np.arange(numClusters):
        x_1 = clusterData[i, 0]
        y_1 = clusterData[i, 1]
        vx_1 = clusterData[i, 2]
        vy_1 = clusterData[i, 3]
        obj_len = clusterData[i, 4]

        x_point = 4096 + int(x_1/pos_resolution)
        y_point = 4096 + int(y_1/pos_resolution)
        speed_x = 1024 + int(vx_1/speed_resolution)
        speed_y = 1024 + int(vy_1/speed_resolution)
        obj_len = obj_len

        objData = cf_obj.pack(0, obj_len, speed_y,
                              speed_x, y_point, x_point, 0)

        checksum = compute_checksum(objData, marker, timestamp, frameCounter)

        rs485Cmd = cf_cmd.pack(objData, frameCounter,
                               timestamp, checksum, marker)

        #num = comPort.write(rs485Cmd)

        #print('Number of characters written = {}'.format(num))

    comPort.close()


if __name__ == "__main__":

    #comPort = rs485_init('COM5', 576000, 8, 'N', 1)

    cf_obj, cf_cmd = rs485_packet_format_init()

    cluster_data = np.array([[-12.5, 5.6, 15.2, 14.5, 3.2],
                             [5.4, 2.4, 12.6, 15.2, 2.5],
                             [4.7, 18.3, 14.2, 8.1, 2.0],
                             [1.8, 13.2, 18.2, 3.1, 1.8],
                             [5.2, 4.1, 15.6, 21.4, 4.2],
                             [5.3, 4.2, 13.2, 12.2, 5.0],
                             [43.2, 41.3, 22.1, 12.0, 2.1],
                             [32.3, 12.0, 12.4, 11.3, 2.1],
                             [21.1, 13.2, 13.5, 10.9, 1.9],
                             [26.2, 15.1, 10.1, 19.3, 1.8]])

    marker = 0xB22B
    timestamp = 0
    frameCounter = 0
    numClusters = 10

    comPort = 'COM5'

    send_cluster_data_rs485(cf_obj, cf_cmd, comPort, marker, timestamp, frameCounter,
                            cluster_data, numClusters)
