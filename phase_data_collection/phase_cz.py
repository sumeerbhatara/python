# -*- coding: utf-8 -*-
"""
Created on Tue May 31 10:33:51 2022

@author: sumeerb
"""

import tkinter as tk
import time
import threading
import ui_handlers
import os
import datetime

root = tk.Tk()

root.geometry("800x500")

root.title("Phase data capture")

def data_capture_prepare():
    nsamples = int(nSamplesTextVar.get().strip())
    nrx = int(nRxTextVar.get().strip())
    nramps = int(nRampTextVar.get().strip())
    comprMode = int(nComprTextVar.get().strip())
    hostIp = hostIpTextVar.get().strip()
    radarIp = radarIpTextVar.get().strip()
    bw = bwTextVar.get().strip()
    temp = tempTextVar.get().strip()
    mode = modeSelect.get().strip()

    ui_handlers.stopCapture = False

    mytcp, myudp = ui_handlers.read_input_cfg(hostIp, radarIp)
    ui_handlers.data_capture_thread_start(mytcp, myudp, nsamples, nrx, nramps)

    return

def stop_capture():
    ui_handlers.stopCapture = True
    return

def isChecked():
    if cb1IntVar.get() == 1:
        ui_handlers.dataSaveTrigger = 1
        ui_handlers.fileCount = 0
        ui_handlers.folderName = os.path.join(os.getcwd(), datetime.datetime.now().strftime('%d%b%Y_%H_%M_%S'), f'{bw}_{temp}_{mode}')
        os.makedirs(ui_handlers.folderName)
    # else:
    #     ui_handlers.dataSaveTrigger = False

    return

#button1 = tk.Button(root, text="Config", height=1, width=10, command=read_input).place(x=40,y=240)
button2 = tk.Button(root, text="Start", height=1, width=10, command=data_capture_prepare).place(x=40,y=350)
button3 = tk.Button(root, text="Stop", height=1, width=10, command=stop_capture).place(x=140,y=350)

label1 = tk.Label(root, text="RadarIP").place(x=40,y=60)
label2 = tk.Label(root, text="Nsamples").place(x=40,y=90)
label3 = tk.Label(root, text="Nrx").place(x=40,y=120)
label4 = tk.Label(root, text="Nramps").place(x=40,y=150)
label5 = tk.Label(root, text="Compr").place(x=40,y=180)
label6 = tk.Label(root, text="IP No.").place(x=40,y=210)
label7 = tk.Label(root, text="BW (MHz)").place(x=40,y=240)
label8 = tk.Label(root, text="Temp (°C)").place(x=40,y=270)
label9 = tk.Label(root, text="Mode").place(x=40,y=300)

label_txt = tk.Label(root, text='')
label_txt.pack(pady=20)

radarIpTextVar = tk.StringVar()
radarIpTextVar.set('192.168.1.100')
sampleEntry = tk.Entry(root, width=15, textvariable=radarIpTextVar).place(x=110,y=60)

nSamplesTextVar = tk.StringVar()
nSamplesTextVar.set('1024')
sampleEntry = tk.Entry(root, width=15, textvariable=nSamplesTextVar).place(x=110,y=90)

nRxTextVar = tk.StringVar()
nRxTextVar.set('8')
rxEntry = tk.Entry(root, width=15, textvariable = nRxTextVar).place(x=110,y=120)

nRampTextVar = tk.StringVar()
nRampTextVar.set('448')
rampEntry = tk.Entry(root, width=15, textvariable=nRampTextVar).place(x=110,y=150)

nComprTextVar = tk.StringVar()
nComprTextVar.set('6')
comprEntry = tk.Entry(root, width=15, textvariable=nComprTextVar).place(x=110,y=180)

hostIpTextVar = tk.StringVar()
hostIpTextVar.set('192.168.1.199')
hostIpEntry = tk.Entry(root, width=15, textvariable=hostIpTextVar).place(x=110,y=210)

bwTextVar = tk.StringVar()
bwTextVar.set('4000')
bwEntry = tk.Entry(root, width=15, textvariable=bwTextVar).place(x=110,y=240)

tempTextVar = tk.StringVar()
tempTextVar.set('30')
tempEntry = tk.Entry(root, width=15, textvariable=tempTextVar).place(x=110,y=270)

# Dropdown menu options
options = [
    "FMCW",
    "LB"
]

# datatype of menu text
modeSelect = tk.StringVar()

# initial menu text
modeSelect.set("FMCW")

# Create Dropdown menu
drop = tk.OptionMenu(root, modeSelect, *options).place(x=110, y=300)
#drop.pack()

cb1IntVar = tk.IntVar()
button4 = tk.Checkbutton(root, text = "SaveData",
                      variable = cb1IntVar,
                      onvalue = 1,
                      offvalue = 0,
                      command = isChecked,
                      height = 2,
                      width = 10).place(x=95, y=380)

def on_closing():
    if tk.messagebox.askokcancel("Quit", "Do you want to quit?"):
        ui_handlers.stopCapture = True
        time.sleep(0.5)
        root.destroy()

root.protocol("WM_DELETE_WINDOW", on_closing)

root.mainloop()