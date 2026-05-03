# -*- coding: utf-8 -*-
"""
Created on Tue May 16 09:08:07 2017

@author: Apu
"""

import socket
import numpy as np
import ui_handlers

class get_data_tcp:

    def __init__(self,ipno,portx,data_flag,NBytesheaderSkip):

# added NBytesheaderSkip

        self.Nbytes= 65535
        self.s = socket.socket()
        self.data_flag= data_flag
        self.NBytesheaderSkip= int(NBytesheaderSkip)

#Can you try adding this in the sts_class_serial_data.py file? This should increase the ethernet throughput.
#Best regards,
#Sumeer

        if (1):
            SEND_BUF_SIZE = 4096
            RECV_BUF_SIZE = 16*1024*1024
            bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_SNDBUF)
            print ("Buffer size [Before]:%d" %bufsize)
            self.s.setsockopt(socket.SOL_TCP,socket.TCP_NODELAY, 1)
            self.s.setsockopt(socket.SOL_SOCKET,socket.SO_SNDBUF,SEND_BUF_SIZE)
            self.s.setsockopt(socket.SOL_SOCKET,socket.SO_RCVBUF,RECV_BUF_SIZE)
            bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_SNDBUF)
            print ("Buffer size Transmit [After]:%d" %bufsize)
            bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF)
            print ("Buffer size Receive [After]:%d" %bufsize)

        #self.host = socket.gethostname()
        self.host = ipno
        self.port = int(portx)

        try:
            self.s.bind((self.host, self.port))
        except:
            print('Warning: Radar is offline or invalid IP')
            print('')

        if (data_flag=='full'):  # Altera does FFT, data received is fft flat32
            dt = np.dtype(np.float32)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='hw_pc_fft'): # PC does FFT, data received is time series int
            dt = np.dtype(np.int16)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='half'): # FPGA does range FFT, saves it in half precision
            dt = np.dtype(np.float16)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='compr'): # compressed range FFT data. Mag=8b, Phase=8b (21/06)
            dt = np.dtype(np.uint8)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='compx'): # compressed range FFT data. Mag=8b, Phase=8b (21/06)
            dt = np.dtype(np.uint8)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='int16'): # In 4414, when we are using internal ADC, time domain data is always in integer mode
            dt = np.dtype(np.int16)
            self.dt = dt.newbyteorder('L')

        # decompress LUT

        UInt= np.arange(256,dtype='float32')
        self.MagLin= (2**(UInt*(29/255.0)-29.0)).astype('float32')

        PhaLin= UInt*(2*np.pi/255.0)-np.pi
        self.PhzLin= np.exp(1j*PhaLin).astype('complex64')
        self.PhxLin= np.exp(-1j*PhaLin).astype('complex64')

        # decompress LUT for 3.0 HW compression

        Intl= np.arange(256,dtype='int32')

        shift= Intl >> 3
        mantissa= Intl & 7
        magMantissaLut = np.array([0.0, 0.09050773, 0.18920712, 0.29683955, 0.41421356,0.54221083, 0.68179283, 0.83400809])

        sfactinit= 1/(2**31-1)
        MagLUTx= (((1 + magMantissaLut[mantissa]) * (2**shift)) + 14)*sfactinit

        self.MagLUT= (MagLUTx).astype('float32')

        return


    def get_frame_module_bytes(self):
        '''get serial data using regular tcp'''

        self.s.listen(5)
        c, addr = self.s.accept()
        l = c.recv(self.Nbytes)
        textv= b''
        while (l):
            textv= textv+l
            l = c.recv(self.Nbytes)

        return textv


    def get_frame_persistent_bytes(self, frameSize):
        '''get serial data using persistent tcp'''

        totalRecvdSize = 0
        recvdSize = 0
        remSize = frameSize

        l = self.c.recv(frameSize)
        textv = b''

        while (remSize > 0):
            l = self.c.recv(remSize)
            textv = textv + l

            recvdSize = len(l)
            totalRecvdSize += recvdSize
            remSize = frameSize - totalRecvdSize

        return textv


    def get_frame_module_bytes_beta(self):
        '''get serial data using regular tcp with list mode - no speed improvements hence not used'''

        self.s.listen(5)
        c, addr = self.s.accept()
        l = c.recv(self.Nbytes)

        fragments= []
        while (l):
            fragments.append(l)
            l = c.recv(self.Nbytes)

        textv= b''.join(fragments)

        return textv


    def bytedata_to_npy_wrapper(self,resRf,nsamp,Nrx,Nramp,sfact,bsel):
        # 'SRIR256_1p7','SRIR144','SRIR16','SRIR16_legacy_fw35'

        #global saveData

        resR= resRf[self.NBytesheaderSkip:]

        # if (bsel=='SRIR16_legacy_fw35'):
        #     x2D,x3D= self.bytedata_to_npy_legacy(resR,nsamp,Nrx,Nramp,sfact)
        # else:
        #     if (self.data_flag=='compr'):
        #         x2D,x3D= self.bytedata_to_npy_compressed_lite(resR,nsamp,Nrx,Nramp,sfact) # uses LUT for de-compression
        #     elif (self.data_flag=='compx'): # 3.0 4414 hw de-compression
        #         x2D,x3D= self.bytedata_to_npy_compressed_hw(resR,nsamp,Nrx,Nramp,sfact) # uses LUT for de-compression
        #     else:
        #         x2D,x3D= self.bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact)

        timestamp = np.frombuffer(resRf[0:4], dtype=np.uint32)*1000.0 + np.frombuffer(resRf[4:8], dtype=np.uint32)/1000.0
        frameno = np.frombuffer(resRf[8:12], dtype=np.uint32)

        return resRf, timestamp, frameno # 3D is (Npts,Nrx,Nramps), 2D is (Npts,NrxXNramps)


    def bytedata_to_npy_wrapper_with_noise_addition(self,resRf,nsamp,Nrx,Nramp,sfact,bsel):
        # 'SRIR256_1p7','SRIR144','SRIR16','SRIR16_legacy_fw35'

        resR= resRf[self.NBytesheaderSkip:]

        if (bsel=='SRIR16_legacy_fw35'):
            x2D,x3D= self.bytedata_to_npy_legacy(resR,nsamp,Nrx,Nramp,sfact)
        else:
            if (self.data_flag=='compr'):
                x2D,x3D= self.bytedata_to_npy_compressed_with_noise_addition(resR,nsamp,Nrx,Nramp,sfact)
            else:
                x2D,x3D= self.bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact)

        return x2D, x3D # 3D is (Npts,Nrx,Nramps), 2D is (Npts,NrxXNramps)


    def bytedata_to_npy_legacy(self,resR,nsamp,Nrx,Nramp,sfact): # fw35 version

        sensorLenAfterZeroPad = 4
        xdata = np.frombuffer(resR, dtype=self.dt).reshape(-1, 2*sensorLenAfterZeroPad).reshape(-1, Nramp, 2*sensorLenAfterZeroPad)

        xRI= (xdata[:,:,0:2*Nrx:2] + 1j*xdata[:,:,1:2*Nrx:2])*sfact # sample real parts

        xRInD= xRI.reshape(-1,Nramp*Nrx) #[nsamp,nRX,Nramp]

        return xRInD,xRI.swapaxes(1,2)


    def bytedata_to_npy(self,resR,nsamp,Nrx,Nramp,sfact):

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
        x2D = (x2D_temp[0::2,:] + 1j*x2D_temp[1::2,:])*sfact # range,NrxXNramp
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D


    def decompress_8b8b(self,MagInt,PhaInt):

        MagLin= 2**(MagInt*(29/255.0)-29.0)
        PhaLin= PhaInt*(2*np.pi/255.0)-np.pi
        dataz= MagLin*np.exp(1j*PhaLin)

        return dataz


    def bytedata_to_npy_compressed(self,resR,nsamp,Nrx,Nramp,sfact):

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
        PhaInt= x2D_temp[0::2,:].astype('float32')
        MagInt= x2D_temp[1::2,:].astype('float32')
        x2D= self.decompress_8b8b(MagInt,PhaInt)
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D


    def bytedata_to_npy_compressed_lite(self,resR,nsamp,Nrx,Nramp,sfact):

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
        PhaInt= x2D_temp[0::2,:]
        MagInt= x2D_temp[1::2,:]

        x2D= self.MagLin[MagInt]*self.PhzLin[PhaInt]
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D


    def bytedata_to_npy_compressed_hw(self,resR,nsamp,Nrx,Nramp,sfact):
# 4441 3.0 de-compression (hw based)

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
        PhaInt= x2D_temp[1::2,:]
        MagInt= x2D_temp[0::2,:]

        # addition to support 3.0 4414 HW based de-compression

        x2D= self.MagLUT[MagInt]*self.PhxLin[PhaInt]#*sfact
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D


    def bytedata_to_npy_compressed_with_noise_addition(self,resR,nsamp,Nrx,Nramp,sfact):
        """Added noise to magnitude & phase data"""

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp

        PhN= (np.random.random((nsamp,Nrx*Nramp))-0.5)*2
        MaN= (np.random.random((nsamp,Nrx*Nramp))-0.5)*2

        PhaInt= (x2D_temp[0::2,:]+PhN).astype('float32')
        MagInt= (x2D_temp[1::2,:]+MaN).astype('float32')
        x2D= self.decompress_8b8b(MagInt,PhaInt)
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D


    def bytedata_to_npy_timedomain(self,resR,nsamp,Nrx,Nramp,sfact):

        a = np.frombuffer(resR, dtype=self.dt)
        x2D_temp = a.reshape(nsamp*4,-1,order='F') # 2Xrange, NrxXNramp
        x2D = (x2D_temp[0::2,:] + 1j*x2D_temp[1::2,:]) # range,NrxXNramp
        x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

        return x2D,x3D