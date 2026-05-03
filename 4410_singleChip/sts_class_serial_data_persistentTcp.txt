# -*- coding: utf-8 -*-
"""
Created on Tue May 16 09:08:07 2017

@author: Apu
"""

import socket
import numpy as np

class get_data_tcp:

    def __init__(self,ipno,data_flag):
        self.Nbytes= 65535
        self.s = socket.socket()
        self.NBytesheaderSkip = int(0)
        self.data_flag= data_flag
#        SEND_BUF_SIZE = 4096 
#        RECV_BUF_SIZE = 2*1024*1024 
#        bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_SNDBUF)
#        print ("Buffer size [Before]:%d" %bufsize)
#        self.s.setsockopt(socket.SOL_TCP,socket.TCP_NODELAY, 1)
#        self.s.setsockopt(socket.SOL_SOCKET,socket.SO_SNDBUF,SEND_BUF_SIZE)
#        self.s.setsockopt(socket.SOL_SOCKET,socket.SO_RCVBUF,RECV_BUF_SIZE)
#        bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_SNDBUF)
#        print ("Buffer size Transmit [After]:%d" %bufsize) 
#        bufsize = self.s.getsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF)
#        print ("Buffer size Receive [After]:%d" %bufsize) 
        #self.host = socket.gethostname() 
        self.host = ipno
        self.port = 12345
        self.s.bind((self.host, self.port))
        self.persistentTcp = 0
        self.c = 0
        self.addr = 0
        
        if (data_flag =='full'):
            dt = np.dtype(np.float32)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='half'):  # Altera does FFT, data received is fft flat32      
            dt = np.dtype(np.float16)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='compr'): # PC does FFT, data received is time series int
            dt = np.dtype(np.uint8)
            self.dt = dt.newbyteorder('L')
        elif (data_flag=='int16'):
            dt = np.dtype(np.int16)
            self.dt = dt.newbyteorder('L')
        
        return

        
    def get_frame_module(self):
        self.s.listen(5)
        c, addr = self.s.accept()
        l = c.recv(self.Nbytes)
        textv= []
        while (l):
            textv= textv+[l.decode()]
            l = c.recv(self.Nbytes)
        res = "".join(textv)
        return res


    def get_frame_module_byes(self):
        self.s.listen(5)
        c, addr = self.s.accept()
        l = c.recv(self.Nbytes)
        textv= b''
        while (l):
            textv= textv+l
            l = c.recv(self.Nbytes)
            #print('Received {} bytes'.format(len(textv)))
        return textv

    def set_persistent_tcp(self):
        self.persistentTcp = 1
        self.s.listen(5)
        self.c, self.addr = self.s.accept()
        
    def get_frame_module_byes_size(self, frameSize):
        totalRecvdSize = 0
        recvdSize = 0
        remSize = frameSize
        
        l = self.c.recv(frameSize)
        textv = b''

        #print('Frame size = {} bytes, len(textv) = {}'.format(frameSize, len(textv)))
        while (remSize > 0):
            l = self.c.recv(remSize)
            textv = textv + l

            recvdSize = len(l)
            totalRecvdSize += recvdSize
            remSize = frameSize - totalRecvdSize
            #print('Total received {} bytes, Received {} bytes, remaining {} bytes, len(textv) = {}'.format(totalRecvdSize, recvdSize, remSize, len(textv)))
        return textv

    def bytes_to_data(self,resR,nsamp,Real_index,Imag_index,sfact,Nrx,Nramp):
            
        xdata= np.frombuffer(resR, dtype=self.dt).reshape(nsamp,-1,order='F') #[nsamp,2*Nrx*Nramp]
    
        ydata= xdata.reshape(-1,Nramp,2*Nrx,order='C') #[nsamp,Nramp,2*nRX]
                    
        xcut= ydata[50:-10,:,:]/16 # for fats mode 4 bit shift
        
        ycut= xcut-np.mean(xcut,axis=0)[None,:,:]
        
        ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
        
        xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
        
        xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],Nramp,Nrx))))
                    
        xfft=np.fft.fft(xwz,axis=0)*sfact
    
        return xfft,xcut
    
    
    def fft_bytes_to_data(self,resR,nsamp,Nrx,Nramp,sfact):
            
        xdata= np.frombuffer(resR, dtype=self.dt).reshape(nsamp,-1,order='F') #[nsamp,2*Nrx*Nramp]
                            
        xRI= (xdata[:,0::2] + 1j*xdata[:,1::2])*sfact # sample real parts
        
        xRInD= xRI.reshape(-1,Nrx,Nramp,order='F') #[nsamp,nRX,Nramp]
    
        xRInDfix= xRInD[:,np.array([2,3,1,0]),:]
		
		#xRInDfix= xRInD[:,np.array([0,1,3,2]),:] # Added by sai to align with C implementation (Rxs named from left to right)
        
        xRIfix= xRInDfix.reshape(-1,Nramp*4,order='F')
    
        return xRIfix,xRInDfix


    def fft_bytes_to_data_Ccode(self,resR,nsamp,Nrx,Nramp,sfact):
           
        a = np.frombuffer(resR, dtype=self.dt)
        
        xdata = a.reshape(-1, Nrx, nsamp*2)
        
        temp = (xdata[:,:,0::2] + 1j*xdata[:,:, 1::2])*sfact
        xRInD = np.transpose(temp,(2,0,1))
        
        xRInDfix= xRInD[:,:,:]
        
        # xRIfix= xRInD.reshape(-1,Nramp*Nrx)
        xRIfix= xRInD.reshape(-1,Nramp*Nrx)
    
        return xRIfix,xRInDfix
    
    def fft_bytes_to_data_v1(self,resR):
           
        a = np.frombuffer(resR, dtype=self.dt)
    
        return a


    def bytedata_to_npy_wrapper(self,resRf,nsamp,Nrx,Nramp,sfact):
        # 'SRIR256_1p7','SRIR144','SRIR16','SRIR16_legacy_fw35'
        
        resR= resRf[self.NBytesheaderSkip:]
        
        if (self.data_flag=='compr'):
            x2D,x3D= self.bytedata_to_npy_compressed(resR,nsamp,Nrx,Nramp,sfact)
        else:
            x2D,x3D= self.bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact)
            
        return x2D, x3D # 3D is (Npts,Nrx,Nramps), 2D is (Npts,NrxXNramps) 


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