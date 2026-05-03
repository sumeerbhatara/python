# -*- coding: utf-8 -*-
"""
Created on Wed Apr  3 11:49:48 2019

@author: Sai Gunaranjan Pelluri
"""
import sys
sys.path.append("..")

#import matlab.engine
import os
import shutil

class set_ti:

    def __init__(self):

        self.RSTD_DLL_Path = 'C:\\ti\\mmwave_studio_02_00_00_02\\mmWaveStudio\\Clients\\RtttNetClientController\\RtttNetClientAPI.dll'
        self.tirawfile= 'C:\\ti\\mmwave_studio_02_00_00_02\\mmWaveStudio\\PostProc\\adc_data.bin'
        
        self.eng = matlab.engine.start_matlab()
        
        self.ErrStatus = self.eng.Init_RSTD_Connection(self.RSTD_DLL_Path)
            
        return


    def get_data(self,fpath,count):
        
        self.ErrStatus = self.eng.RSTD_Interface()
        
        file_size= os.stat(self.tirawfile).st_size
        
        while (file_size<1000):
            self.ErrStatus = self.eng.RSTD_Interface()
        else:
            shutil.copyfile(self.tirawfile,fpath+'Radar_Data_'+str(count)+'.bin')
            
        return
    