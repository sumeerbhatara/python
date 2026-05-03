# -*- coding: utf-8 -*-
"""
Created on Wed Jun  1 09:00:16 2022

@author: sumeerb
"""

from sts_class_serial_data import get_data_tcp
from sts_class_udp_data import get_data_udp

import numpy as np
import threading
import datetime
import sys
import os

folderName = None
dataSaveTrigger = 0
createFolder = 1
fileCount = 0
stopCapture = False
saveData = False
mytcp = False
myudp = False
bw = 4000
temp = 30
mode = 'FMCW'

udpString1 = [
                'SPIWR 1 0xAE 0x6167',
                'SPIRD 1 0xAE',
                'SPIWB 1 0xAF 1 0 3',
                'SPIRD 1 0xAF',
                'READ_ADC_OUT 0xE38B',
                'READ_ADC_OUT 0xF38B',
                'SPIWB 1 0xAF 1 0 0',
                'SPIWR 2 0xAE 0x6167',
                'SPIRD 2 0xAE',
                'SPIWB 2 0xAF 1 0 3',
                'SPIRD 2 0xAF',
                'READ_ADC_OUT 0xE38B',
                'READ_ADC_OUT 0xF38B',
                'SPIWB 2 0xAF 1 0 0'
             ]

udpString2 = [
                'SPIWR 1 0xD7 0x6167',
                'SPIRD 1 0xD7',
                'SPIWB 1 0xD4 2 1 3',
                'SPIRD 1 0xD4',
                'READ_ADC_OUT 0xE38B',
                'READ_ADC_OUT 0xF38B',
                'SPIWB 1 0xD4 2 1 0',
                'SPIWR 2 0xD7 0x6167',
                'SPIRD 2 0xD7',
                'SPIWB 2 0xD4 2 1 3',
                'SPIRD 2 0xD4',
                'READ_ADC_OUT 0xE38B',
                'READ_ADC_OUT 0xF38B',
                'SPIWB 2 0xD4 2 1 0'
             ]

readTempStr = ['READ_TEMP']

configStr = [
              'PCPORT 12345',
              'RUN_MODE rawRecord',
              'FRAME_PERIODICITY 100'
            ]

def read_input_cfg(hostIp, radarIp):
    # nsamples = int(phase_cz.nSamplesTextVar.get().strip())
    # nrx = int(phase_cz.nRxTextVar.get().strip())
    # nramps = int(phase_cz.nRampTextVar.get().strip())
    # comprMode = int(phase_cz.nComprTextVar.get().strip())
    # hostIp = phase_cz.hostIpTextVar.get().strip()
    # radarIp = phase_cz.radarIpTextVar.get().strip()

    # if ((comprMode < 0) or (comprMode > 6)):
    #     phase_cz.label_txt.config(text='Invalid compression mode. Valid value is between 0 and 6')
    #     sys.exit()

    # dataFlagArray = ['int16', 'int32', 'int16', 'half', 'half', 'int32', 'compx']

    # dataflag = dataFlagArray[comprMode]
    dataflag = 'compx'

    # print('Nsamples = {}, Nrx = {}, Nramps = {}'.format(nsamples, nrx, nramps))

    #comprModeArray = np.array([4, 8, 4, 4, 4, 8, 2])
    #bytesPerSample = comprModeArray[comprMode]

    mytcp = get_data_tcp(hostIp, 12345, dataflag, 128)
    myudp = get_data_udp(radarIp, 8888)

    status = myudp.write_server_command_beta(f'DISPLAYIP {hostIp}')
    statusArr = myudp.write_bunch_of_commands(configStr)

    print('Mode selected is {}'.format(modeSelect.get()))

    return mytcp, myudp

def data_capture_thread_start(mytcp, myudp, nsamples, nrx, nramps):
    t1 = threading.Thread(target=start_data_capture, args=(mytcp, myudp, nsamples, nrx, nramps))
    t1.start()
    #start_data_capture(mytcp, nsamples, nrx, nramps)

def start_data_capture(mytcp, myudp, nsamples, nrx, nramps):
    global stopCapture, saveData, createFolder, fileCount, dataSaveTrigger, folderName
    global bw, temp, mode

    adcOut1 = np.zeros((4))
    adcOut2 = np.zeros((4))

    while(stopCapture == False):
        resR = mytcp.get_frame_module_bytes() # tcp receive

        resRf, timestamp, frameno = mytcp.bytedata_to_npy_wrapper(resR,nsamples,nrx,nramps,1.0, 'SRIR144V2_MRR')

        if (dataSaveTrigger == 1):
            fname = os.path.join(folderName, f'Radar_Data_fd_{fileCount}.bin')
            fptr = open(fname, 'wb')
            print(f'Opening file {fname} for writing')

            fptr.write(resRf)
            fptr.close()

            fileCount = fileCount + 1

            if (fileCount >= 10):
                fileCount = 0
                dataSaveTrigger = 0

                statusArr1 = myudp.write_bunch_of_commands(udpString1)
                statusArr2 = myudp.write_bunch_of_commands(udpString2)
                statusArr3 = myudp.write_bunch_of_commands(readTempStr)

                adcOut1[0] = float(statusArr1[4].strip().split(':')[1].split(' ')[2].split('(')[1])
                adcOut1[1] = float(statusArr1[5].strip().split(':')[1].split(' ')[2].split('(')[1])

                adcOut1[2] = float(statusArr1[11].strip().split(':')[1].split(' ')[2].split('(')[1])
                adcOut1[3] = float(statusArr1[12].strip().split(':')[1].split(' ')[2].split('(')[1])

                adcOut2[0] = float(statusArr2[4].strip().split(':')[1].split(' ')[2].split('(')[1])
                adcOut2[1] = float(statusArr2[5].strip().split(':')[1].split(' ')[2].split('(')[1])

                adcOut2[2] = float(statusArr2[11].strip().split(':')[1].split(' ')[2].split('(')[1])
                adcOut2[3] = float(statusArr2[12].strip().split(':')[1].split(' ')[2].split('(')[1])

                arr = statusArr3[0].strip().split(':')[1].split('(')[1].split(')')[0].split(', ')

                fname = os.path.join(folderName, 'ADC_data.txt')
                fptr = open(fname, 'w')

                fptr.write('{:.3f}, {:.3f}, {:.3f}, {:.3f}, {:.3f}, {:.3f}, {:.3f}, {:.3f}'.
                           format(adcOut1[0], adcOut1[1], adcOut1[2], adcOut1[3],
                                  adcOut2[0], adcOut2[1], adcOut2[2], adcOut2[3]))
                fptr.close()

                fname = os.path.join(folderName, 'temperature.txt')
                fptr = open(fname, 'w')
                fptr.write('{:.1f}, {:.1f}, {:.1f}'.format(float(arr[0]), float(arr[1]), float(arr[2])))
                fptr.close()

        ct = datetime.datetime.now()
        print('{}, Frame = {}'.format(str(ct), frameno))

    return