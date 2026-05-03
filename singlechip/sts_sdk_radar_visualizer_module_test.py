# -*- coding: utf-8 -*-
"""
Created on Sun Nov 10 19:48:53 2019

@author: Apu Sivadas, SteradianSemi
"""

import sys
import os
sys.path.append("..")
import sts_sdk_radar_visualizer_module


def load_json_setting_with_inputfile(fname):

    f = open(fname,'r')
    data= f.read()
    f.close()
    
    entry_defaults= eval(data)

    return entry_defaults


def create_iterlist(txsel,rxsel):

    txrx_sel=[]
    
    for t in txsel:
        for r in rxsel:
            mystr= 'TX'+str(t)+'_'+'RX'+str(r)
            txrx_sel.append(mystr)
        
    return txrx_sel

###################################
# Load defaults:
###################################

json_fname= 'ui_defaults.json'
entry_defaults= load_json_setting_with_inputfile(json_fname)

###################################
# Customer specific changes:
###################################

entry_defaults['Nframes']= 100 # No of frames you want to view/save
entry_defaults['pipno']= '192.168.1.133' # your laptop IP number
entry_defaults['pdutPort']= '12345'  # your opened / available port no
entry_defaults['pRAWdatapath']= '.\\data_save\\raw_data\\' # path where you want to save your raw data
entry_defaults['rxsel']= [10] # Which RX channels you would like to be viewed/saved
entry_defaults['txsel']= [0] # Which TX channels you would like to be viewed/saved

###################################
# Need to edit basis:
###################################

entry_defaults['txrxsel_iterlist']= create_iterlist(entry_defaults['txsel'],entry_defaults['rxsel']) # do not edit

Max_Range= 1 # or 0. If 1, the display shows the full range. else till 15m.
cal_folder='' # this is not set
data_save=1 # 1 means the code saves your data

if not os.path.exists(entry_defaults['pRAWdatapath']):
    os.makedirs(entry_defaults['pRAWdatapath'])

###################################
# Call the TD engine:
###################################
                    
sts_sdk_radar_visualizer_module.sts_tdomain_viewer_beta(cal_folder,Max_Range,data_save,entry_defaults)
