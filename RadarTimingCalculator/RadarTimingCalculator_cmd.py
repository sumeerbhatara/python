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


def Line_9_onLoadData(uiName, widgetName, Figure, rampup, ramphold, rampdown, quiescent, pllSettling, tsync, tidle):
    axs = Fun.G_UIElementArray[uiName]['Canvas_axs']
    canvas = Fun.G_UIElementArray[uiName]['Canvas_plot']
    axs.clear()

    diagram = Diagram(axs)

    v1 = diagram.vertex(xy=(.2, 1.8), marker='None')
    v2 = diagram.vertex(xy=(.2, -2.2), marker='None')

    if ramphold > 0:
        v3 = diagram.vertex(xy=(.6, 1.8), marker='None')
        v4 = diagram.vertex(xy=(.6, -0.6), marker='None')

        v5a = diagram.vertex(xy=(.7, 1.8), marker='None')
        v6a = diagram.vertex(xy=(.7, 0), marker='None')

        v5 = diagram.vertex(xy=(.8, 1.8), marker='None')
        v6 = diagram.vertex(xy=(.8, 0), marker='None')
    else:
        v3 = diagram.vertex(xy=(.8, 1.8), marker='None')
        v4 = diagram.vertex(xy=(.8, -0.6), marker='None')

        v5 = diagram.vertex(xy=(.9, 1.8), marker='None')
        v6 = diagram.vertex(xy=(.9, 0), marker='None')

    v7 = diagram.vertex(xy=(1.0, 1.8), marker='None')
    v8 = diagram.vertex(xy=(1.0, -2.2), marker='None')

    v1a = diagram.vertex(xy=(.25, 1.8), marker='None')
    v2a = diagram.vertex(xy=(.25, 0), marker='None')

    if ramphold > 0:
        va = diagram.vertex(xy=(.22, 1.6), marker='None')
        vb = diagram.vertex(xy=(.58, 1.6), marker='None')

        vm = diagram.vertex(xy=(.62, 1.6), marker='None')
        vn = diagram.vertex(xy=(.68, 1.6), marker='None')

        vc = diagram.vertex(xy=(.72, 1.6), marker='None')
        vd = diagram.vertex(xy=(.78, 1.6), marker='None')

        ve = diagram.vertex(xy=(.82, 1.6), marker='None')
        vf = diagram.vertex(xy=(0.98, 1.6), marker='None')

        vg = diagram.vertex(xy=(.22, -0.5), marker='None')
        vh = diagram.vertex(xy=(.58, -0.5), marker='None')

        vi = diagram.vertex(xy=(.62, -0.5), marker='None')
        vj = diagram.vertex(xy=(0.98, -0.5), marker='None')
    else:
        va = diagram.vertex(xy=(.22, 1.6), marker='None')
        vb = diagram.vertex(xy=(.78, 1.6), marker='None')

        vc = diagram.vertex(xy=(.82, 1.6), marker='None')
        vd = diagram.vertex(xy=(.88, 1.6), marker='None')

        ve = diagram.vertex(xy=(.92, 1.6), marker='None')
        vf = diagram.vertex(xy=(0.98, 1.6), marker='None')

        vg = diagram.vertex(xy=(.22, -0.5), marker='None')
        vh = diagram.vertex(xy=(.78, -0.5), marker='None')

        vi = diagram.vertex(xy=(.82, -0.5), marker='None')
        vj = diagram.vertex(xy=(0.98, -0.5), marker='None')

    vk = diagram.vertex(xy=(.22, 0.5), marker='None')
    vl = diagram.vertex(xy=(0.23, 0.5), marker='None')

    l12 = diagram.line(v1, v2, arrow=False, lw='0.8', color='gray', style='dashed')
    l34 = diagram.line(v3, v4, arrow=False, lw='0.8', color='gray', style='dashed')
    l56 = diagram.line(v5, v6, arrow=False, lw='0.8', color='gray', style='dashed')

    if ramphold > 0:
        l5a6a = diagram.line(v5a, v6a, arrow=False, lw='0.8', color='gray', style='dashed')

    l78 = diagram.line(v7, v8, arrow=False, lw='0.8', color='gray', style='dashed')
    l12a = diagram.line(v1a, v2a, arrow=False, lw='0.8', color='gray', style='dashed')

    lm1 = diagram.line(va, vb, arrow=False, lw='0.8', color='gray', style='normal')
    lm1.add_arrow(style='normal', t=0.999, direction=1, width=0.04, length=0.04, color='gray')
    lm1.add_arrow(style='normal', t=0.001, direction=-1, width=0.04, length=0.04, color='gray')

    if ramphold > 0:
        lmhold = diagram.line(vm, vn, arrow=False, lw='0.8', color='gray', style='normal')
        lmhold.add_arrow(style='normal', t=0.999, direction=1, width=0.04, length=0.04, color='gray')
        lmhold.add_arrow(style='normal', t=0.001, direction=-1, width=0.04, length=0.04, color='gray')

    lm2 = diagram.line(vc, vd, arrow=False, lw='0.8', color='gray', style='normal')
    lm2.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm2.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm3 = diagram.line(ve, vf, arrow=False, lw='0.8', color='gray', style='normal')
    lm3.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm3.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm3a = diagram.line(vk, vl, arrow=False, lw='0.8', color='gray', style='dashed')
    lm3a.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm3a.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm4 = diagram.line(vg, vh, arrow=False, lw='0.8', color='gray', style='normal')
    lm4.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm4.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm5 = diagram.line(vi, vj, arrow=False, lw='0.8', color='gray', style='normal')
    lm5.add_arrow(style='normal', t=0.999, direction=1, width=0.05, length=0.04, color='gray')
    lm5.add_arrow(style='normal', t=0.001, direction=-1, width=0.05, length=0.04, color='gray')

    lm1.text('Rampup = {:.3f} \u03BCs'.format(rampup), t=0.4, y=0.08, fontsize=9, fontfamily='Arial')

    if ramphold > 0:
        lmhold.text('Ramphold = {:.3f} \u03BCs'.format(ramphold), t=0.4, y=0.08, fontsize=9, fontfamily='Arial')

    lm2.text('Rampdown = {:.3f} \u03BCs'.format(rampdown), t=0.0, y=0.25, fontsize=9, fontfamily='Arial')
    lm3.text('Quiescent = {:.3f} \u03BCs'.format(quiescent), t=0.0, y=0.08, fontsize=9, fontfamily='Arial')
    lm3a.text('PLL settling = {:.3f} \u03BCs'.format(pllSettling), t=0.0, y=0.08, fontsize=9, fontfamily='Arial')

    if np.isclose(tsync, int(tsync)):
        lm4.text('$t_{{\mathrm{{sync}}}} = {:d}$'.format(int(tsync)), t=0.4, y=0.1, fontsize=12, fontfamily='Roboto')
    else:
        lm4.text('$t_{{\mathrm{{sync}}}} = {:.3f}$'.format(tsync), t=0.4, y=0.1, fontsize=12, fontfamily='Roboto')

    if np.isclose(tidle, int(tidle)):
        lm5.text('$t_{{\mathrm{{idle}}}} = {:d}$'.format(int(tidle)), t=0.2, y=0.1, fontsize=12, fontfamily='Roboto')
    else:
        lm5.text('$t_{{\mathrm{{idle}}}} = {:.3f}$'.format(tidle), t=0.2, y=0.1, fontsize=12, fontfamily='Roboto')

    diagram.plot()

    if ramphold > 0:
        x = [.2, .6]
        y = [.2, 1.4]
        axs.plot(x, y, lw=2, color='tab:orange')

        x = [.6, .7]
        y = [1.4, 1.4]
        axs.plot(x, y, lw=2, color='tab:pink')

        x = [.7, .8]
        y = [1.4, .2]
        axs.plot(x, y, lw=2, color='tab:green')

        x = [.8, 1.0]
        y = [.2, .2]
        axs.plot(x, y, lw=2, color='tab:blue')

        x = [.2, .2]
        y = [-2, -0.8]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.2, .6]
        y = [-0.8, -0.8]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.6, .6]
        y = [-0.8, -2]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.6, 1.0]
        y = [-2, -2]
        axs.plot(x, y, lw=2, color='tab:gray')
    else:
        x = [.2, .8]
        y = [.2, 1.4]
        axs.plot(x, y, lw=2, color='tab:orange')

        x = [.8, .9]
        y = [1.4, .2]
        axs.plot(x, y, lw=2, color='tab:green')

        x = [.9, 1.0]
        y = [.2, .2]
        axs.plot(x, y, lw=2, color='tab:blue')

        x = [.2, .2]
        y = [-2, -0.8]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.2, .8]
        y = [-0.8, -0.8]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.8, .8]
        y = [-0.8, -2]
        axs.plot(x, y, lw=2, color='tab:gray')

        x = [.8, 1.0]
        y = [-2, -2]
        axs.plot(x, y, lw=2, color='tab:gray')

    labels = [item.get_text() for item in axs.get_xticklabels()]

    empty_string_labels = ['']*len(labels)
    axs.set_xticklabels(empty_string_labels)

    labels = [item.get_text() for item in axs.get_yticklabels()]

    empty_string_labels = ['']*len(labels)
    axs.set_yticklabels(empty_string_labels)

    canvas.draw()


def Submit_onClick(uiName, widgetName):
    nSamples = Fun.GetTKVariable(uiName, 'ComboBox_15')
    pllSettlingTime = float(Fun.GetTKVariable(uiName, 'Entry_7'))
    decimation = float(Fun.GetTKVariable(uiName, 'ComboBox_16'))
    interchirpTime = float(Fun.GetTKVariable(uiName, 'Entry_7a'))

    Fun.G_UIElementArray[uiName]['Text_e'].delete("1.0", "end")
    Fun.G_UIElementArray[uiName]['Text_12'].delete("1.0", "end")

    if not Fun.G_UIElementArray[uiName]['Checkbutton1'].get():

        print('Samples = {}, pllSettlingTime = {}, decimation = {}, interchirpTime = {}'.
              format(nSamples, pllSettlingTime, decimation, interchirpTime))

        if decimation == 1:
            decimationMode = 3
        elif decimation == 2:
            decimationMode = 2
        else:
            decimationMode = 1

        samplingRate = 112.5/decimation

        print('Sampling rate = {}'.format(samplingRate))

        rampDownFound = False

        count = 0
        while not rampDownFound:
            rampUpTime = nSamples/samplingRate + pllSettlingTime
            rampUpTimeQuant = int((rampUpTime + 0.2)/0.4) * 0.4 + (count * 0.4)
            rampHoldTime = 0

            for k in np.arange(40) + 1:
                rampDownTime = float(format((rampUpTimeQuant/k), '.8f'))

                print('k = {}, rampDownTime = {}'.format(k, rampDownTime))

                rampDownCount = float(format(rampDownTime * 160, '.8f'))
                rampDownTime/0.0625
                if (np.isclose(rampDownCount, int(rampDownCount))) and (rampDownTime >= 2) and (rampDownTime <= 4):
                    rampDownFound = True
                    break

            if rampDownFound:
                break

            count = count + 1
            break

        interchirpTimeBy0p4 = int(float(format(interchirpTime/0.4, '.8f')))

        if np.isclose(interchirpTime, interchirpTimeBy0p4 * 0.4):
            pass
        else:
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Inter chirp time is not in resolution of 0.4us\n')

        quiescentTime = float(format(interchirpTime - (rampUpTimeQuant + rampHoldTime + rampDownTime), '.8f'))

        if quiescentTime < 0:
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Quiescent time is negative\n')

        # Ramp up time should be multiple of 0.4us
        rampUpTimeBy0p4 = int(float(format(rampUpTimeQuant/0.4, '.8f')))
        tsync = float(format(rampUpTimeQuant * 112.5, '.8f'))
        tidle = float(format((rampHoldTime + rampDownTime + quiescentTime) * 112.5, '.8f'))

        if np.isclose(rampUpTimeQuant, rampUpTimeBy0p4 * 0.4):
            Fun.G_UIElementArray[uiName]['Entry_38'].config({"disabledbackground": "#4d4d4d"})
            Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:d}'.format(int(tsync)))
        else:
            Fun.G_UIElementArray[uiName]['Entry_38'].config({"disabledbackground": "red"})
            Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:3f}'.format(tsync))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tsync is not integer\n')
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Rampup time is not in resolution of 0.4us\n')

        # Ramp hold time should be multiple of 0.00625us
        rampHoldTimeBy0p00625 = int(float(format(rampHoldTime/0.00625, '.8f')))
        if np.isclose(rampHoldTime, rampHoldTimeBy0p00625):
            Fun.G_UIElementArray[uiName]['Entry_34'].config({"disabledbackground": "#4d4d4d"})
        else:
            Fun.G_UIElementArray[uiName]['Entry_34'].config({"disabledbackground": "red"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Ramphold time is not in resolution of 0.00625us\n')

        # RampUpTime/RampDownTime should be an integer
        rampUpTimeByRampDownTime = int(float(format(rampUpTimeQuant/rampDownTime, '.8f')))

        if np.isclose(rampUpTimeQuant, rampUpTimeByRampDownTime * rampDownTime):
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"background": "#ffffff", "foreground": "#000000"})
        else:
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"background": "red", "foreground": "#ffffff"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'RampupTime/RampdownTime is not an integer\n')

        # Totaltime should be a multiple of 0.4us
        totalTime = float(format(rampUpTimeQuant + rampHoldTime + rampDownTime + quiescentTime, '.8f'))
        totalTimeBy0p4 = int(float(format(totalTime/0.4, '.8f')))

        if np.isclose(totalTime, totalTimeBy0p4 * 0.4):
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "#4d4d4d"})
            Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))
        else:
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "red"})
            Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Total ramp time is not in resolution of 0.4us\n')

        print('totalTime = {}, sum = {}'.
              format(totalTime * 400, (rampUpTimeQuant + rampHoldTime + rampDownTime + quiescentTime) * 1000))

        if np.isclose(tidle, int(tidle)):
            Fun.G_UIElementArray[uiName]['Entry_39'].config({"disabledbackground": "#4d4d4d"})
            Fun.G_UIElementVariableArray[uiName]['Entry_39'].set('{:d}'.format(int(tidle)))
        else:
            Fun.G_UIElementArray[uiName]['Entry_39'].config({"disabledbackground": "red"})
            Fun.G_UIElementVariableArray[uiName]['Entry_39'].set('{:3f}'.format(tidle))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tidle is not integer\n')

        print('tsync = {}, tidle = {}'.format(tsync, tidle))

        if (decimation == 2) and ((tsync % 2) != 0):
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tsync is not multiple of 2 when decimation is div2\n')
        elif (decimation == 4) and ((tsync % 4) != 0):
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tsync is not multiple of 4 when decimation is div4\n')

        Fun.G_UIElementArray[uiName]['Text_12'].insert(INSERT,
                                    'PROFILE 1, 160, 2000, {:.3f}, {:.3f}, {:.3f}, {:.3f}, 1, 0, 0, 1\n'
                                    .format(rampUpTimeQuant, rampHoldTime, rampDownTime, quiescentTime))
        Fun.G_UIElementArray[uiName]['Text_12'].insert(INSERT, 'DFECFG 1, {:2d}\n'.format(decimationMode))

        Fun.G_UIElementVariableArray[uiName]['Entry_28'].set('{:.3f}'.format(rampUpTimeQuant))
        Fun.G_UIElementVariableArray[uiName]['Entry_34'].set('{:.3f}'.format(rampHoldTime))
        Fun.G_UIElementVariableArray[uiName]['Entry_31'].set('{:.3f}'.format(rampDownTime))
        Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))

        Entry_Ft = tkinter.font.Font(family='Roboto', size=10, weight='normal', slant='roman', underline=0, overstrike=0)

        Line_9_onLoadData(uiName, 'Canvas_9', Fun.GetUserData(uiName, 'Canvas_9', 'ChartFigure'),
                          rampUpTimeQuant, rampHoldTime, rampDownTime, quiescentTime, pllSettlingTime, tsync, tidle)
    else:
        print('Processing user inputs')
        nSamples = Fun.GetTKVariable(uiName, 'ComboBox_15')
        pllSettlingTime = float(Fun.GetTKVariable(uiName, 'Entry_7'))
        rampUpTime = float(Fun.GetTKVariable(uiName, 'Entry_28'))
        rampHoldTime = float(Fun.GetTKVariable(uiName, 'Entry_34'))
        rampDownTime = float(Fun.GetTKVariable(uiName, 'Entry_31'))
        quiescentTime = float(Fun.GetTKVariable(uiName, 'Entry_37'))

        print('rampup = {:.3f}, ramphold = {:.3f}, rampdown = {:.3f}, quiescent = {:.3f}'.
              format(rampUpTime, rampHoldTime, rampDownTime, quiescentTime))

        if decimation == 1:
            decimationMode = 3
        elif decimation == 2:
            decimationMode = 2
        else:
            decimationMode = 1

        samplingRate = 112.5/decimation

        if rampUpTime >= (nSamples/samplingRate + pllSettlingTime):
            Fun.G_UIElementArray[uiName]['Entry_28'].config({"background": "#ffffff", "foreground": "#000000"})
        else:
            Fun.G_UIElementArray[uiName]['Entry_28'].config({"background": "red", "foreground": "#ffffff"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT,
                                    'Rampup time is not sufficient to capture {} samples. '
                                    'Need minimum {:.3f} us\n'.format(nSamples, nSamples/samplingRate + pllSettlingTime))

        rampUpTimeBy0p4 = int(float(format(rampUpTime/0.4, '.8f')))
        tsync = float(format(rampUpTime * 112.5, '.8f'))
        tidle = float(format((rampHoldTime + rampDownTime + quiescentTime) * 112.5, '.8f'))

        if np.isclose(rampUpTime, rampUpTimeBy0p4 * 0.4):
            Fun.G_UIElementArray[uiName]['Entry_31'].config({"background": "#ffffff", "foreground": "#000000"})
            Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:d}'.format(int(tsync)))
        else:
            Fun.G_UIElementArray[uiName]['Entry_31'].config({"background": "red", "foreground": "#ffffff"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Rampup time is not in resolution of 0.4us\n')

        # RampUpTime/RampDownTime should be an integer
        rampUpTimeByRampDownTime = int(float(format(rampUpTime/rampDownTime, '.8f')))

        if np.isclose(rampUpTime, rampUpTimeByRampDownTime * rampDownTime):
            Fun.G_UIElementArray[uiName]['Entry_31'].config({"background": "#ffffff", "foreground": "#000000"})
        else:
            Fun.G_UIElementArray[uiName]['Entry_31'].config({"background": "red", "foreground": "#ffffff"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'RampupTime/RampdownTime is not an integer\n')

        print('rampRatio = {:.8f}'.format(rampUpTimeByRampDownTime))

        tsync = float(format(rampUpTime * 112.5, '.8f'))
        if np.isclose(tsync, int(tsync)):
            Fun.G_UIElementArray[uiName]['Entry_38'].config({"disabledbackground": "#4d4d4d", "disabledforeground": "#ffffff"})
            Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:d}'.format(int(tsync)))
        else:
            print('tsync is not an integer')
            Fun.G_UIElementArray[uiName]['Entry_38'].config({"disabledbackground": "red", "disabledforeground": "#ffffff"})
            Fun.G_UIElementVariableArray[uiName]['Entry_38'].set('{:.3f}'.format(tsync))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tsync is not an integer\n')

        tidle = float(format((rampHoldTime + rampDownTime + quiescentTime) * 112.5, '.8f'))

        if np.isclose(tidle, int(tidle)):
            Fun.G_UIElementArray[uiName]['Entry_39'].config({"disabledbackground": "#4d4d4d", "disabledforeground": "#ffffff"})
            Fun.G_UIElementVariableArray[uiName]['Entry_39'].set('{:d}'.format(int(tidle)))
            print('tidle = {:d}'.format(int(tidle)))
        else:
            Fun.G_UIElementArray[uiName]['Entry_39'].config({"disabledbackground": "red", "disabledforeground": "#ffffff"})
            Fun.G_UIElementVariableArray[uiName]['Entry_39'].set('{:3f}'.format(tidle))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'tidle is not an integer\n')
            print('tidle = {:.3f}'.format(tidle))

        # Ramp hold time should be multiple of 0.00625us
        rampHoldTimeBy0p00625 = int(float(format(rampHoldTime/0.00625, '.8f')))
        if np.isclose(rampHoldTime, rampHoldTimeBy0p00625):
            Fun.G_UIElementArray[uiName]['Entry_34'].config({"background": "#ffffff", "foreground": "#000000"})
        else:
            Fun.G_UIElementArray[uiName]['Entry_34'].config({"background": "red", "foreground": "#ffffff"})
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Ramphold time is not in resolution of 0.00625us\n')

        # Totaltime should be a multiple of 0.4us
        totalTime = float(format(rampUpTime + rampHoldTime + rampDownTime + quiescentTime, '.8f'))
        totalTimeBy0p4 = int(float(format(totalTime/0.4, '.8f')))

        if np.isclose(totalTime, totalTimeBy0p4 * 0.4):
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "#4d4d4d"})
            Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))
        else:
            Fun.G_UIElementArray[uiName]['Entry_37'].config({"disabledbackground": "red"})
            Fun.G_UIElementVariableArray[uiName]['Entry_37'].set('{:.3f}'.format(quiescentTime))
            Fun.G_UIElementArray[uiName]['Text_e'].insert(INSERT, 'Total ramp time is not in resolution of 0.4us\n')

        print('totalTime = {}, sum = {}'.
              format(totalTime * 400, (rampUpTime + rampHoldTime + rampDownTime + quiescentTime) * 1000))

        Line_9_onLoadData(uiName, 'Canvas_9', Fun.GetUserData(uiName, 'Canvas_9', 'ChartFigure'),
                          rampUpTime, rampHoldTime, rampDownTime, quiescentTime, pllSettlingTime, tsync, tidle)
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

    Fun.G_UIElementArray['RadarTimingCalculator']['Label_14'].config(text=
                        'Output is {} samples at {:.3f} Msps'.format(nsamples, rate))
    print('selected decimation = {}'.format(decimation))


def samplesCombo_onEnter(eventObject):
    nsamples = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_15')
    decimation = Fun.GetTKVariable('RadarTimingCalculator', 'ComboBox_16')

    if decimation == 1:
        rate = 112.5
    elif decimation == 2:
        rate = 56.25
    else:
        rate = 28.125

    Fun.G_UIElementArray['RadarTimingCalculator']['Label_14'].config(text=
                         'Output is {} samples at {:.3f} Msps'.format(nsamples, rate))
    print('selected samples = {}'.format(nsamples))


def Button_11_onCommand(uiName,widgetName):
    pass


def checkbutton_clicked(uiName, widgetName):
    if Fun.G_UIElementArray[uiName]['Checkbutton1'].get():
        Fun.G_UIElementArray[uiName]['Entry_28'].configure(state='normal')
        Fun.G_UIElementArray[uiName]['Entry_31'].configure(state='normal')
        Fun.G_UIElementArray[uiName]['Entry_34'].configure(state='normal')
        Fun.G_UIElementArray[uiName]['Entry_37'].configure(state='normal')
    else:
        Fun.G_UIElementArray[uiName]['Entry_28'].configure(state='disabled')
        Fun.G_UIElementArray[uiName]['Entry_31'].configure(state='disabled')
        Fun.G_UIElementArray[uiName]['Entry_34'].configure(state='disabled')
        Fun.G_UIElementArray[uiName]['Entry_37'].configure(state='disabled')
    pass
