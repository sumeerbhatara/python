#coding=utf-8
import sys
import os
from   os.path import abspath, dirname
sys.path.append(abspath(dirname(__file__)))
import tkinter
import tkinter.filedialog
from   tkinter import *
import Fun
import numpy as np
import pandas as pd
from feynman import Diagram
from decimal import *

ElementBGArray = {}
ElementBGArray_Resize = {}
ElementBGArray_IM = {}

def Line_9_onLoadData(uiName, widgetName, Figure, rampup):
    arr_width = .009
    a = Figure.add_subplot(111)
    a.clear()

    ax = Figure.add_axes([0,0,1,1], frameon=False)

    #ax = Fun.G_UIElementArray[uiName]['ax']

    a.axis('off')

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    diagram = Diagram(a)

    v1 = diagram.vertex(xy=(.2,1.8), marker='None')
    v2 = diagram.vertex(xy=(.2,0.0), marker='None')
    v3 = diagram.vertex(xy=(.8,1.8), marker='None')
    v4 = diagram.vertex(xy=(.8,0.0), marker='None')

    v5 = diagram.vertex(xy=(.9,1.8), marker='None')
    v6 = diagram.vertex(xy=(.9,0), marker='None')

    v7 = diagram.vertex(xy=(1.1,1.8), marker='None')
    v8 = diagram.vertex(xy=(1.1,0.0), marker='None')

    va = diagram.vertex(xy=(.22,1.6), marker='None')
    vb = diagram.vertex(xy=(.78,1.6), marker='None')

    vc = diagram.vertex(xy=(.82,1.6), marker='None')
    vd = diagram.vertex(xy=(.88,1.6), marker='None')

    ve = diagram.vertex(xy=(.92,1.6), marker='None')
    vf = diagram.vertex(xy=(1.08,1.6), marker='None')

    vg = diagram.vertex(xy=(.22,-0.5), marker='None')
    vh = diagram.vertex(xy=(.78,-0.5), marker='None')

    vi = diagram.vertex(xy=(.82,-0.5), marker='None')
    vj = diagram.vertex(xy=(1.08,-0.5), marker='None')

    l12 = diagram.line(v1, v2, arrow=False, lw='0.8', color='gray', style='dashed')
    l34 = diagram.line(v3, v4, arrow=False, lw='0.8', color='gray', style='dashed')
    l56 = diagram.line(v5, v6, arrow=False, lw='0.8', color='gray', style='dashed')
    l78 = diagram.line(v7, v8, arrow=False, lw='0.8', color='gray', style='dashed')

    lm1 = diagram.line(va, vb, arrow=False, lw='0.8', color='gray', style='normal')
    lm1.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm1.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm2 = diagram.line(vc, vd, arrow=False, lw='0.8', color='gray', style='normal')
    lm2.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm2.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm3 = diagram.line(ve, vf, arrow=False, lw='0.8', color='gray', style='normal')
    lm3.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm3.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm4 = diagram.line(vg, vh, arrow=False, lw='0.8', color='gray', style='normal')
    lm4.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm4.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm5 = diagram.line(vi, vj, arrow=False, lw='0.8', color='gray', style='normal')
    lm5.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm5.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    print('rampupTime = {}'.format(rampup))
    lm1.text('Rampup = {}'.format(rampup), t=0.4, y=0.08, fontsize=9, fontfamily='Arial')
    lm2.text('Rampdown', t=0.0, y=0.25, fontsize=9, fontfamily='Arial')
    lm3.text('Quiescent', t=0.1, y=0.08, fontsize=9, fontfamily='Arial')

    lm4.text('$t_{\mathrm{sync}}$', t=0.4, y=0.1, fontsize=12, fontfamily='Arial')
    lm5.text('$t_{\mathrm{idle}}$', t=0.4, y=0.1, fontsize=12, fontfamily='Arial')

    diagram.plot()

    x = [.2, .4, .8]
    y = [.2, .6, 1.4]
    a.plot(x, y, lw=2, color='tab:orange')

    x = [.8, .9]
    y = [1.4,.2]
    a.plot(x, y, lw=2, color='tab:green')

    x = [.9,1.1]
    y = [.2,.2]
    a.plot(x, y, lw=2, color='tab:blue')

    x = [.2, .2]
    y = [-2, -0.8]
    a.plot(x, y, lw=2, color='tab:gray')

    x = [.2, .8]
    y = [-0.8, -0.8]
    a.plot(x, y, lw=2, color='tab:gray')

    x = [.8, .8]
    y = [-0.8, -2]
    a.plot(x, y, lw=2, color='tab:gray')

    x = [.8, 1.1]
    y = [-2, -2]
    a.plot(x, y, lw=2, color='tab:gray')

    labels = [item.get_text() for item in a.get_xticklabels()]

    empty_string_labels = ['']*len(labels)
    a.set_xticklabels(empty_string_labels)

    labels = [item.get_text() for item in a.get_yticklabels()]

    empty_string_labels = ['']*len(labels)
    a.set_yticklabels(empty_string_labels)

def Submit_onClick(uiName, widgetName):
    nSamples = Fun.GetTKVariable(uiName, 'ComboBox_15')
    pllSettlingTime = Fun.GetTKVariable(uiName, 'Entry_7')
    decimation = Fun.GetTKVariable(uiName, 'ComboBox_16')
    interchirpTime = Fun.GetTKVariable(uiName, 'Entry_7a')

    timingFail = False

    print('Samples = {}, pllSettlingTime = {}, decimation = {}, interchirpTime = {}'.
          format(nSamples, pllSettlingTime, decimation, interchirpTime))

    samplingRate = 112.5/decimation

    print('Sampling rate = {}'.format(samplingRate))

    rampDownFound = False

    count = 0
    while (rampDownFound == False):
        rampUpTime = nSamples/samplingRate + float(pllSettlingTime)
        rampUpTimeInt = int((rampUpTime + 0.2)/0.4) * 0.4 + (count * 0.4)
        rampHoldTime = 0

        for k in np.arange(40) + 1:
            rampDownTime = float('{:.5f}'.format(rampUpTimeInt/k))

            print('k = {}, rampDownTime = {}'.format(k, rampDownTime))

            if ((rampDownTime * 160).is_integer() and (rampDownTime >= 2) and (rampDownTime <= 4)):
                break

        if (rampDownFound == True):
            break

        count = count + 1
        break

    quiescentTime = float('{:.3f}'.format(interchirpTime) - (rampUpTimeInt + rampHoldTime + rampDownTime))

    if (quiescentTime < 0):
        timingFail = True

    if (timingFail == False):
        totalTimeInt = float('{:.5f}'.format((rampUpTimeInt + rampHoldTime + rampDownTime + quiescentTime)/0.4))

        print('totalTime = {}, sum = {}'.
              format(totalTimeInt * 400, (rampUpTimeInt + rampHoldTime + rampDownTime + quiescentTime) * 1000))

        tsync = int(rampUpTimeInt * 112.5)
        tidle = int(totalTimeInt * 112.5) - tsync

        print('tsync = {}, tidle = {}'.format(tsync, tidle))

        if (decimation == 2) and ((tsync % 2) == 0):
            timingFail = True
        elif (decimation == 4) and ((tsync % 4) == 0):
            timingFail = True

        if (int((totalTimeInt * 400)) == int((rampUpTimeInt + rampHoldTime + rampDownTime + quiescentTime) * 1000)):
            print('All conditions passed')
            timingFail = False
        else:
            timingFail = True

    Fun.G_UIElementVariableArray[uiName]['Entry_28'].set('{:.3f}'.format(rampUpTimeInt))
    Fun.G_UIElementVariableArray[uiName]['Entry_34'].set('{:.3f}'.format(rampHoldTime))
    Fun.G_UIElementVariableArray[uiName]['Entry_31'].set('{:.3f}'.format(rampDownTime))
    Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))

    Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:5d}'.format(tsync))
    Fun.G_UIElementVariableArray[uiName]['Entry_39'].set('{:5d}'.format(tidle))

    Entry_Ft = tkinter.font.Font(family='Roboto', size=10, weight='normal', slant='roman', underline=0, overstrike=0)

    if (timingFail == True):
        Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "red"})
    else:
        Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "#4d4d4d",
                                                         "disabledforeground": "#ffffff"})
        Fun.G_UIElementArray[uiName]['Entry_37'].configure(font=Entry_Ft)

    Fun.G_UIElementArray[uiName]['Canvas_9'].pack_forget()
    #Line_9_onLoadData(uiName, 'Canvas_9', Fun.GetUserData(uiName,'Canvas_9','ChartFigure'), rampUpTimeInt)
    #Fun.G_UIElementArray[uiName]['Canvas_9'].pack()

    return

def decimationCombo_onEnter(eventObject):
    nsamples = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_15')
    decimation = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_16')

    if decimation == 1:
        rate = 112.5
    elif decimation == 2:
        rate = 56.25
    else:
        rate = 28.125

    Fun.G_UIElementArray['RadarTimingCalculator']['Label_14'].config(text='Output is {} samples at {:.3f} Msps'.format(nsamples, rate))
    print('selected decimation = {}'.format(decimation))
    #print(eventObject)

def samplesCombo_onEnter(eventObject):
    nsamples = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_15')
    decimation = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_16')

    if decimation == 1:
        rate = 112.5
    elif decimation == 2:
        rate = 56.25
    else:
        rate = 28.125

    Fun.G_UIElementArray['RadarTimingCalculator']['Label_14'].config(text='Output is {} samples at {:.3f} Msps'.format(nsamples, rate))
    print('selected samples = {}'.format(nsamples))
    #print(eventObject)

def Button_11_onCommand(uiName,widgetName):
    pass
