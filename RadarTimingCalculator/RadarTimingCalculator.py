#coding=utf-8
#import libs
import sys
import RadarTimingCalculator_cmd
import RadarTimingCalculator_sty
import Fun
import os
import tkinter
from   tkinter import *
import tkinter.ttk
import tkinter.font
#Add your Varial Here: (Keep This Line of comments)
#Define UI Class
class  RadarTimingCalculator:
    def __init__(self,root,isTKroot = True):
        uiName = self.__class__.__name__
        self.uiName = uiName
        Fun.Register(uiName,'UIClass',self)
        self.root = root
        self.isTKroot = isTKroot
        Fun.Register(uiName,'root',root)
        style = RadarTimingCalculator_sty.SetupStyle()
        if isTKroot == True:
            root.title("Radar Timing Calculator v1.0")
            Fun.CenterDlg(uiName,root,1600,600)
            root['background'] = '#efefef'
        Form_1= tkinter.Canvas(root,width = 10,height = 4)
        Form_1.pack(fill=BOTH,expand=True)
        Form_1.configure(bg = "#efefef")
        Form_1.configure(highlightthickness = 0)
        Fun.Register(uiName,'Form_1',Form_1)
        #Create the elements of root

        #######################################################################
        # Samples
        #######################################################################
        Label_2 = tkinter.Label(Form_1,text="Samples")
        Fun.Register(uiName,'Label_2',Label_2,'lab_samples')
        Fun.SetControlPlace(uiName,'Label_2',32,37,125,20)
        Label_2.configure(anchor = "w")
        Label_2.configure(relief = "flat")
        Label_2_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_2.configure(font = Label_2_Ft)

        ComboBox_15_Variable = Fun.AddTKVariable(uiName,'ComboBox_15')
        ComboBox_15 = tkinter.ttk.Combobox(Form_1,textvariable=ComboBox_15_Variable, state="readonly", font='Roboto 10')
        Fun.Register(uiName,'ComboBox_15',ComboBox_15,'comboBox_samples')
        Fun.SetControlPlace(uiName,'ComboBox_15',183,37,85,26)
        ComboBox_15.configure(state = "normal")
        ComboBox_15["values"]=['128','256','512','1024','2048','4096']
        ComboBox_15.current(4)
        ComboBox_15.bind("<<ComboboxSelected>>", RadarTimingCalculator_cmd.samplesCombo_onEnter)

        #######################################################################
        # PLL Settling Time
        #######################################################################
        Label_3 = tkinter.Label(Form_1, text="PLL Settling")
        Fun.Register(uiName,'Label_3',Label_3,'lab_pllSettlingTime]')
        Fun.SetControlPlace(uiName,'Label_3',32,81,125,22)
        Label_3.configure(anchor = "w")
        Label_3.configure(relief = "flat")
        Label_3_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_3.configure(font = Label_3_Ft)

        Entry_7_Variable = Fun.AddTKVariable(uiName,'Entry_7','')
        Entry_7 = tkinter.Entry(Form_1,textvariable=Entry_7_Variable, font='Roboto 10')
        Fun.Register(uiName,'Entry_7',Entry_7,'entry_pllSettlingTime')
        Fun.SetControlPlace(uiName,'Entry_7',183,79,85,27)
        Entry_7.configure(relief = "sunken")
        Fun.SetTKVariable(uiName, 'Entry_7', 2.6)

        Label_8 = tkinter.Label(Form_1,text="\u03BCs")
        Fun.Register(uiName,'Label_8',Label_8,'lab_us')
        Fun.SetControlPlace(uiName,'Label_8',272,81,29,20)
        Label_8.configure(relief = "flat")
        Label_8_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_8.configure(font = Label_8_Ft)

        #######################################################################
        # Interchirp Time
        #######################################################################
        Label_3a = tkinter.Label(Form_1,text="Interchirp time")
        Fun.Register(uiName,'Label_3a',Label_3a,'lab_interchirpTime]')
        Fun.SetControlPlace(uiName,'Label_3a',32,125,140,22)
        Label_3a.configure(anchor = "w")
        Label_3a.configure(relief = "flat")
        Label_3a_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_3a.configure(font = Label_3a_Ft)

        Entry_7a_Variable = Fun.AddTKVariable(uiName,'Entry_7a','')
        Entry_7a = tkinter.Entry(Form_1,textvariable=Entry_7a_Variable, font='Roboto 10')
        Fun.Register(uiName,'Entry_7a',Entry_7a,'entry_interchirpTime')
        Fun.SetControlPlace(uiName,'Entry_7a',183,123,85,27)
        Entry_7a.configure(relief = "sunken")
        Fun.SetTKVariable(uiName, 'Entry_7a', 44)

        Label_8a = tkinter.Label(Form_1,text="\u03BCs")
        Fun.Register(uiName,'Label_8a',Label_8a,'lab_us')
        Fun.SetControlPlace(uiName,'Label_8a',272,125,29,20)
        Label_8a.configure(relief = "flat")
        Label_8a_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_8a.configure(font = Label_8a_Ft)

        Label_14 = tkinter.Label(Form_1,text="Output is 2048 samples at 56.25 Msps")
        Fun.Register(uiName,'Label_14',Label_14,'output_rate')
        Fun.SetControlPlace(uiName,'Label_14',32,213,235,20)
        Label_14.configure(anchor = "w")
        Label_14.configure(relief = "flat")
        Label_14_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_14.configure(font = Label_14_Ft)

        #######################################################################
        # Error log
        #######################################################################
        Label_15 = tkinter.Label(Form_1,text="Error log")
        Fun.Register(uiName,'Label_15',Label_15,'output_rate')
        Fun.SetControlPlace(uiName,'Label_15',32,381,235,20)
        Label_15.configure(anchor = "w")
        Label_15.configure(relief = "flat")
        Label_15_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_15.configure(font = Label_15_Ft)

        Text_e = tkinter.Text(Form_1)
        Fun.Register(uiName,'Text_e',Text_e)
        Fun.SetControlPlace(uiName,'Text_e',32,401,540,60)
        Text_e.configure(relief = "sunken", font=("Consolas", 10))

        #######################################################################
        # Decimation
        #######################################################################
        Label_13 = tkinter.Label(Form_1,text="Decimation")
        Fun.Register(uiName,'Label_13',Label_13,'lab_decimation')
        Fun.SetControlPlace(uiName,'Label_13',32,169,125,20)
        Label_13.configure(anchor = "w")
        Label_13.configure(relief = "flat")
        Label_13_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_13.configure(font = Label_13_Ft)

        ComboBox_16_Variable = Fun.AddTKVariable(uiName,'ComboBox_16')
        ComboBox_16 = tkinter.ttk.Combobox(Form_1,textvariable=ComboBox_16_Variable, state="readonly", font='Roboto 10')
        Fun.Register(uiName,'ComboBox_16',ComboBox_16,'comboBox_decimation')
        Fun.SetControlPlace(uiName,'ComboBox_16',183,167,85,27)
        ComboBox_16.configure(state = "readonly")
        ComboBox_16["values"]=['1','2','4']
        ComboBox_16.current(1)
        ComboBox_16.bind("<<ComboboxSelected>>", RadarTimingCalculator_cmd.decimationCombo_onEnter)

        #######################################################################
        # Figure
        #######################################################################
        Canvas_9 = Fun.BuildChart('Line',uiName,Form_1,'Canvas_9')
        Fun.Register(uiName,'Canvas_9',Canvas_9)
        Fun.SetControlPlace(uiName,'Canvas_9',600,37,950,520)
        RadarTimingCalculator_cmd.Line_9_onLoadData(uiName, 'Canvas_9', Fun.GetUserData(uiName,'Canvas_9','ChartFigure'), 39.2, 0, 2.8, 2.0, 2.6, 4410, 540)

        # ax = Fun.GetUserData(uiName,'Canvas_9','ChartFigure').add_subplot(111)
        # ax.axis('off')
        #
        # ax.set_xlim(0, 1)
        # ax.set_ylim(0, 1)
        # Fun.Register(uiName, 'ax', ax)

        #######################################################################
        # Submit
        #######################################################################
        Button_10 = tkinter.Button(Form_1,text="Submit")
        Fun.Register(uiName,'Button_10',Button_10,'button_submit')
        Fun.SetControlPlace(uiName,'Button_10',183,257,85,41)
        Button_10.configure(command=lambda:RadarTimingCalculator_cmd.Submit_onClick(uiName,"Button_10"))
        Button_10_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Button_10.configure(font = Button_10_Ft)

        #######################################################################
        # Rampup
        #######################################################################
        Label_27 = tkinter.Label(Form_1,text="Rampup")
        Fun.Register(uiName,'Label_27',Label_27,'Rampup')
        Fun.SetControlPlace(uiName,'Label_27',320,41,110,20)
        Label_27.configure(anchor = "w")
        Label_27.configure(relief = "flat")
        Label_27_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_27.configure(font = Label_27_Ft)

        Entry_28_Variable = Fun.AddTKVariable(uiName,'Entry_28','')
        Entry_28 = tkinter.Entry(Form_1,textvariable=Entry_28_Variable, state=DISABLED)
        Fun.Register(uiName,'Entry_28',Entry_28)
        Fun.SetControlPlace(uiName,'Entry_28',430,37,100,28)
        Entry_28.configure(relief = "sunken")
        Entry_28_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_28.configure(font = Entry_28_Ft)
        Entry_28.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Fun.SetTKVariable(uiName, 'Entry_28', 39.200)

        Label_29 = tkinter.Label(Form_1,text="\u03BCs")
        Fun.Register(uiName,'Label_29',Label_29)
        Fun.SetControlPlace(uiName,'Label_29',540,37,21,20)
        Label_29.configure(relief = "flat")
        Label_29_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_29.configure(font = Label_29_Ft)

        #######################################################################
        # Rampdown
        #######################################################################
        Label_30 = tkinter.Label(Form_1,text="Rampdown")
        Fun.Register(uiName,'Label_30',Label_30)
        Fun.SetControlPlace(uiName,'Label_30',320,125,110,20)
        Label_30.configure(anchor = "w")
        Label_30.configure(relief = "flat")
        Label_30_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_30.configure(font = Label_30_Ft)

        Entry_31_Variable = Fun.AddTKVariable(uiName,'Entry_31','')
        Entry_31 = tkinter.Entry(Form_1,textvariable=Entry_31_Variable, state=DISABLED)
        Fun.Register(uiName,'Entry_31',Entry_31)
        Fun.SetControlPlace(uiName,'Entry_31',430,121,100,28)
        Entry_31.configure(relief = "sunken")
        Entry_31_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_31.configure(font = Entry_31_Ft)
        Entry_31.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Fun.SetTKVariable(uiName, 'Entry_31', 2.800)

        Label_32 = tkinter.Label(Form_1, text="\u03BCs")
        Fun.Register(uiName,'Label_32', Label_32)
        Fun.SetControlPlace(uiName, 'Label_32', 540, 121, 21, 20)
        Label_32.configure(relief = "flat")
        Label_32_Ft=tkinter.font.Font(family='Roboto', size=10, weight='normal', slant='roman', underline=0, overstrike=0)
        Label_32.configure(font = Label_32_Ft)

        #######################################################################
        # Ramphold
        #######################################################################
        Label_33 = tkinter.Label(Form_1,text="Ramphold")
        Fun.Register(uiName,'Label_33',Label_33)
        Fun.SetControlPlace(uiName,'Label_33',320,83,110,20)
        Label_33.configure(anchor = "w")
        Label_33.configure(relief = "flat")
        Label_33_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_33.configure(font = Label_33_Ft)

        Entry_34_Variable = Fun.AddTKVariable(uiName,'Entry_34','')
        Entry_34 = tkinter.Entry(Form_1,textvariable=Entry_34_Variable, state=DISABLED)
        Fun.Register(uiName,'Entry_34',Entry_34)
        Fun.SetControlPlace(uiName,'Entry_34',430,79,100,28)
        Entry_34.configure(relief = "sunken")
        Entry_34_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_34.configure(font = Entry_34_Ft)
        Entry_34.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Fun.SetTKVariable(uiName, 'Entry_34', 0.000)

        Label_35 = tkinter.Label(Form_1,text="\u03BCs")
        Fun.Register(uiName,'Label_35',Label_35)
        Fun.SetControlPlace(uiName,'Label_35',540,79,21,20)
        Label_35.configure(relief = "flat")
        Label_35_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_35.configure(font = Label_35_Ft)

        #######################################################################
        # Quiescent
        #######################################################################
        Label_36 = tkinter.Label(Form_1,text = "Quiescent")
        Fun.Register(uiName,'Label_36',Label_36)
        Fun.SetControlPlace(uiName,'Label_36', 320, 169, 110, 20)
        Label_36.configure(anchor = "w")
        Label_36.configure(relief = "flat")
        Label_36_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_36.configure(font = Label_36_Ft)

        Entry_37_Variable = Fun.AddTKVariable(uiName, 'Entry_37','')
        Entry_37 = tkinter.Entry(Form_1, textvariable=Entry_37_Variable, state=DISABLED)
        Fun.Register(uiName, 'Entry_37', Entry_37)
        Fun.SetControlPlace(uiName, 'Entry_37', 430, 165, 100, 28)
        Entry_37.configure(relief = "sunken")
        Entry_37_Ft=tkinter.font.Font(family='Roboto', size=9,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_37.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Entry_37.configure(font=Entry_37_Ft)
        Fun.SetTKVariable(uiName, 'Entry_37', 2.000)

        Label_38 = tkinter.Label(Form_1,text="\u03BCs")
        Fun.Register(uiName,'Label_38',Label_38)
        Fun.SetControlPlace(uiName,'Label_38',540,165,21,20)
        Label_38.configure(relief = "flat")
        Label_38_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_38.configure(font = Label_38_Ft)
        #Inital all element's Data
        Fun.InitElementData(uiName)

        #######################################################################
        # tsync
        #######################################################################
        Label_37 = tkinter.Label(Form_1,text = "tsync")
        Fun.Register(uiName,'Label_37',Label_37)
        Fun.SetControlPlace(uiName,'Label_37', 320, 213, 110, 20)
        Label_37.configure(anchor = "w")
        Label_37.configure(relief = "flat")
        Label_37_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_37.configure(font = Label_37_Ft)

        Entry_38_Variable = Fun.AddTKVariable(uiName, 'Entry_38','')
        Entry_38 = tkinter.Entry(Form_1, textvariable=Entry_38_Variable, state=DISABLED)
        Fun.Register(uiName, 'Entry_38', Entry_38)
        Fun.SetControlPlace(uiName, 'Entry_38', 430, 209, 100, 28)
        Entry_38.configure(relief = "sunken")
        Entry_38_Ft=tkinter.font.Font(family='Roboto', size=9,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_38.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Entry_38.configure(font=Entry_38_Ft)
        Fun.SetTKVariable(uiName, 'Entry_38', 4410)

        Label_37a = tkinter.Label(Form_1,text = "int")
        Fun.Register(uiName,'Label_37a',Label_37a)
        Fun.SetControlPlace(uiName,'Label_37a', 540, 209, 21, 20)
        Label_37a.configure(anchor = "w")
        Label_37a.configure(relief = "flat")
        Label_37a_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_37a.configure(font = Label_37a_Ft)

        #######################################################################
        # tidle
        #######################################################################
        Label_38 = tkinter.Label(Form_1,text = "tidle")
        Fun.Register(uiName,'Label_38',Label_38)
        Fun.SetControlPlace(uiName,'Label_38', 320, 257, 110, 20)
        Label_38.configure(anchor = "w")
        Label_38.configure(relief = "flat")
        Label_38_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_38.configure(font = Label_38_Ft)

        Entry_39_Variable = Fun.AddTKVariable(uiName, 'Entry_39','')
        Entry_39 = tkinter.Entry(Form_1, textvariable=Entry_39_Variable, state=DISABLED)
        Fun.Register(uiName, 'Entry_39', Entry_39)
        Fun.SetControlPlace(uiName, 'Entry_39', 430, 253, 100, 28)
        Entry_39.configure(relief = "sunken")
        Entry_39_Ft=tkinter.font.Font(family='Roboto', size=9,weight='normal',slant='roman',underline=0,overstrike=0)
        Entry_39.config({"disabledbackground": "#4d4d4d",
                         "disabledforeground": "#ffffff"})
        Entry_39.configure(font=Entry_39_Ft)
        Fun.SetTKVariable(uiName, 'Entry_39', 540)

        Label_38a = tkinter.Label(Form_1,text = "int")
        Fun.Register(uiName,'Label_38a',Label_38a)
        Fun.SetControlPlace(uiName,'Label_38a', 540, 253, 21, 20)
        Label_38a.configure(anchor = "w")
        Label_38a.configure(relief = "flat")
        Label_38a_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_38a.configure(font = Label_38a_Ft)

        #######################################################################
        # User inputs
        #######################################################################
        Checkbutton1 = IntVar()
        Fun.Register(uiName, 'Checkbutton1', Checkbutton1)

        Button1 = tkinter.Checkbutton(Form_1, text="Enable user inputs",
                                      variable = Checkbutton1,
                                      onvalue = 1,
                                      offvalue = 0,
                                      height = 2,
                                      width = 10, command = RadarTimingCalculator_cmd.checkbutton_clicked)
        Fun.Register(uiName,'Button1',Button1)
        Fun.SetControlPlace(uiName,'Button1', 320, 297, 120, 20)
        Button1.configure(command=lambda:RadarTimingCalculator_cmd.checkbutton_clicked(uiName,"Button1"))
        Button1_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Button1.configure(font = Button1_Ft)
        #Add Some Logic Code Here: (Keep This Line of comments)

        #######################################################################
        # Command
        #######################################################################
        Label_16 = tkinter.Label(Form_1,text="Command log")
        Fun.Register(uiName,'Label_16',Label_16,'command_log')
        Fun.SetControlPlace(uiName,'Label_16',32,472,235,20)
        Label_16.configure(anchor = "w")
        Label_16.configure(relief = "flat")
        Label_16_Ft=tkinter.font.Font(family='Roboto', size=10,weight='normal',slant='roman',underline=0,overstrike=0)
        Label_16.configure(font = Label_16_Ft)

        Text_12 = tkinter.Text(Form_1)
        Fun.Register(uiName,'Text_12',Text_12)
        Fun.SetControlPlace(uiName,'Text_12',32,492,495,60)
        Text_12.configure(relief = "sunken", font = ("Consolas", 10))

        #Exit Application: (Keep This Line of comments)
        if self.isTKroot == True:
            self.root.protocol('WM_DELETE_WINDOW', self.exit)

    def modified(self, event):
        print(self.ComboBox_16.get())

    def exit(self):
        if self.isTKroot == True:
            self.root.destroy()

#Create the root of Kinter
if  __name__ == '__main__':

    root = tkinter.Tk()
    MyDlg = RadarTimingCalculator(root)
    root.mainloop()
