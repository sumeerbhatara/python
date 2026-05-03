# -*- coding: utf-8 -*-
"""
Created on Tue May 16 09:08:07 2017

@author: Apu
"""

import socket
import numpy as np

class get_data_tcp:

    def __init__(self,ipno,tcp_port,data_flag,chunkSize,nBytePerFrm):
        self.Nbytes= chunkSize
        self.s = socket.socket()         
        #self.host = socket.gethostname() 
        self.host = ipno
        self.port = tcp_port
        self.frmSize = nBytePerFrm

        try:                 
            self.s.bind((self.host, self.port))
        except:
            print('Error connecting the specified IP - invalid IP')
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
        
        xRIfix= xRInDfix.reshape(-1,72,order='F')
    
        return xRIfix,xRInDfix


#    def fft_bytes_to_data_Ccode(self,resR,nsamp,Nrx,sensorLenAfterZeroPad,Nramp,sfact):
#        
#        #xdata= np.frombuffer(resR, dtype=self.dt).reshape(2*Nrx*Nramp,-1,order='F') #[2*Nrx*Nramp, nsamp]
#        
#        #xdata= np.frombuffer(resR, dtype=self.dt).reshape(-1,Nramp,2*sensorLenAfterZeroPad,order='C') #[2*Nrx*Nramp, nsamp]  
#        xdata = np.frombuffer(resR, dtype=self.dt).reshape(-1, 2*sensorLenAfterZeroPad).reshape(-1, Nramp, 2*sensorLenAfterZeroPad)
#        xdata = xdata[:, :, 0:2*Nrx].reshape(-1,2*Nrx*Nramp)
#                    
#        xRI= (xdata[:,0::2] + 1j*xdata[:,1::2])*sfact # sample real parts
#        
#        xRInD= xRI.reshape(-1,Nrx,Nramp,order='F') #[nsamp,nRX,Nramp]
#    
#        #xRInDfix= xRInD[:,np.array([2,3,1,0]),:]
#		
#        xRInDfix= xRInD[:,np.array([0,1,2,3]),:] # Added by sai to align with C implementation (Rxs named from left to right)
#        
#        xRIfix= xRInDfix.reshape(-1,Nramp*Nrx,order='F')
#    
#        return xRIfix,xRInDfix


    def fft_bytes_to_data_Ccode(self,resR,nsamp,Nrx,Nramp,sfact):
        sensorLenAfterZeroPad = 4
        xdata = np.frombuffer(resR, dtype=self.dt).reshape(-1, 2*sensorLenAfterZeroPad).reshape(-1, Nramp, 2*sensorLenAfterZeroPad)
        
        xRI= (xdata[:,:,0:2*Nrx:2] + 1j*xdata[:,:,1:2*Nrx:2])*sfact # sample real parts
        
        xRInD= xRI.reshape(-1,Nramp*Nrx) #[nsamp,nRX,Nramp]
        
        return xRInD,xRI.swapaxes(1,2)


    def fft_bytes_to_data_Ccode_128ramps(self,resR,nsamp,Nrx,Nramp,sfact):
                
#        Changed on 04 Feb 2019        
        a = np.frombuffer(resR, dtype=self.dt)
        xdata = a.reshape(-1, Nrx, nsamp*2)
        
        temp = (xdata[:,:,0::2] + 1j*xdata[:,:, 1::2])*sfact
        xRInD = np.transpose(temp,(2,0,1))
        
        xRInDfix= xRInD[:,:,:] # Added by sai to align with C implementation (Rxs named from left to right)
        
        xRIfix= xRInD.reshape(-1,Nramp*Nrx)
    
        return xRIfix,xRInDfix.swapaxes(1,2)
    