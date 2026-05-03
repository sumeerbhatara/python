#!/usr/bin/env python
#coding=utf-8
#This file does not support direct editing

import os
from   os.path import abspath, dirname
from   PIL import Image,ImageTk
import tkinter
import tkinter.simpledialog
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import matplotlib.pyplot as plt

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": 'cm'})

G_UIElementArray={}
G_UIElementPlaceArray={}
G_UIElementUserDataArray={}
G_UIElementVariableArray={}
G_UIElementIconArray={}
G_UIInputDataArray={}
G_UIElementAlias={}
G_UIGroupDictionary={}
G_UIStyleDictionary={}
G_CanvasFontDictory={}
G_CanvasImageDictory={}
G_CurrentFilePath=None
G_CutContent=None
def Register(uiName,elementName,element,alias=None,groupName=None,styleName=None):
    """Register a control to record it:Param1：uiName, Param2:elementName，Param3：element"""
    if uiName not in G_UIElementArray:
        G_UIElementArray[uiName]={}
        G_UIElementAlias[uiName]={}
        G_UIElementPlaceArray[uiName]={}
        G_UIGroupDictionary[uiName]={}
        G_UIStyleDictionary[uiName]={}
        G_CanvasFontDictory[uiName]={}
        G_CanvasImageDictory[uiName]={}
        G_UIElementIconArray[uiName]={}
        G_UIElementIconArray[uiName]['MainMenu'] = {}
        G_UIElementIconArray[uiName]['SysTray'] = {}
    G_UIElementArray[uiName][elementName]=element
    if alias:
        G_UIElementAlias[uiName][alias]=elementName
    if groupName:
        G_UIGroupDictionary[uiName][elementName]=groupName
    if styleName:
        G_UIStyleDictionary[uiName][elementName]=styleName
    if elementName.find('TreeView_') >= 0:
        G_UIElementIconArray[uiName][elementName]={}
def DestroyUI(uiName):
    """Destroy an UI: parameter 1: UI name"""
    if uiName in G_UIElementArray:
        root = GetElement(uiName,"root")
        if root is not None:
            root.destroy()
        G_UIElementArray.pop(uiName)
        G_UIElementAlias.pop(uiName)
        G_UIElementPlaceArray.pop(uiName)
        G_UIGroupDictionary.pop(uiName)
        G_UIStyleDictionary.pop(uiName)
        G_CanvasFontDictory.pop(uiName)
        G_CanvasImageDictory.pop(uiName)
        G_UIElementIconArray.pop(uiName)
def GetElement(uiName,elementName):
    """Get the Element:Param1：uiName, Param2：elementName"""
    if uiName in G_UIElementAlias:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            return G_UIElementArray[uiName][elementName]
    return None
def GetElementName(element):
    """Get the interface class name and control name of the control: parameter 1: control"""
    for uiName in G_UIElementArray:
        for elementName in G_UIElementArray[uiName]:
            if G_UIElementArray[uiName][elementName] == element:
                return uiName,elementName
    return None,None
def GetElementType(uiName,elementName):
    """Get control type: parameter 1: interface class name, parameter 2: control name."""
    if uiName in G_UIElementAlias:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            splitArray = elementName.split('_')
            return splitArray[0]
    return None
def AddTKVariable(uiName,elementName,defaultValue = None):
    """Add a TKiner Variable to Control:Param1：uiName, Param2:elementName,Param3:Default Value"""
    if uiName not in G_UIElementVariableArray:
        G_UIElementVariableArray[uiName]={}
    NameLower = elementName.lower()
    if NameLower.find('combobox_') >= 0:
        G_UIElementVariableArray[uiName][elementName]=tkinter.IntVar()
    elif NameLower.find('group_') >= 0:
        G_UIElementVariableArray[uiName][elementName]=tkinter.IntVar()
    elif NameLower.find('checkbutton_') >= 0:
        G_UIElementVariableArray[uiName][elementName]=tkinter.BooleanVar()
    else:
        G_UIElementVariableArray[uiName][elementName]=tkinter.StringVar()
    if defaultValue:
        G_UIElementVariableArray[uiName][elementName].set(defaultValue)
    return G_UIElementVariableArray[uiName][elementName]
def SetTKVariable(uiName,elementName,value):
    """Set the TKiner Variable of Control:Param1：uiName, Param2:elementName, Param3:value"""
    if uiName in G_UIElementVariableArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        if elementName in G_UIElementVariableArray[uiName]:
            G_UIElementVariableArray[uiName][elementName].set(value)
        if elementName in G_UIGroupDictionary[uiName]:
            GroupName = G_UIGroupDictionary[uiName][elementName]
            if GroupName in G_UIElementVariableArray[uiName]:
                G_UIElementVariableArray[uiName][GroupName].set(value)
def GetTKVariable(uiName,elementName):
    """Get the TKiner Variable of Control:Param1：uiName, Param2:elementName"""
    if uiName in G_UIElementVariableArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        if elementName in G_UIElementVariableArray[uiName]:
            return G_UIElementVariableArray[uiName][elementName].get()
        if elementName in G_UIGroupDictionary[uiName]:
            GroupName = G_UIGroupDictionary[uiName][elementName]
            if GroupName in G_UIElementVariableArray[uiName]:
                return G_UIElementVariableArray[uiName][GroupName].get()
    return None
def AddUserData(uiName,elementName,dataName,datatype,datavalue,isMapToText):
    """Add a user data to control.The parameter dataname is the data name and datatype is the data type, which can include int, float, string, list, dictionary, etc. generally, the control is operated by the right mouse button in the design software and set in the pop-up "bind data variable".The parameter datavalue is the data value, and ismaptotext is whether to directly reflect the data to the text variable of the control"""
    global G_UIElementUserDataArray
    if uiName not in G_UIElementUserDataArray:
        G_UIElementUserDataArray[uiName]={}
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if elementName not in G_UIElementUserDataArray[uiName]:
        G_UIElementUserDataArray[uiName][elementName]=[]
    else:
        for EBData in G_UIElementUserDataArray[uiName][elementName]:
            if EBData[0] == dataName:
                EBData[1] = datatype
                EBData[2] = datavalue
                EBData[3] = isMapToText
                if EBData[3] == 1:
                    SetText(uiName,elementName,datavalue)
                return
    G_UIElementUserDataArray[uiName][elementName].append([dataName,datatype,datavalue,isMapToText])
def SetUserData(uiName,elementName,dataName,datavalue):
    """Set the user data value of the control. Parameter 1: interface class name, parameter 2: control name, parameter 3: dataname is the data name, and parameter 4: datavalue is the data value."""
    global G_UIElementUserDataArray
    if uiName in G_UIElementUserDataArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        if elementName in G_UIElementUserDataArray[uiName]:
            for EBData in G_UIElementUserDataArray[uiName][elementName]:
                if EBData[0] == dataName:
                    EBData[2] = datavalue
                    if EBData[3] == 1:
                        SetText(uiName,elementName,datavalue)
                    return
def GetUserData(uiName,elementName,dataName):
    """Get the user data value of the control.Parameter 1: interface class name, parameter 2: control name, parameter 3: dataname is data name."""
    global G_UIElementUserDataArray
    if  uiName in G_UIElementUserDataArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        if elementName in G_UIElementUserDataArray[uiName]:
            for EBData in G_UIElementUserDataArray[uiName][elementName]:
                if EBData[0] == dataName:
                    if EBData[1]=='int':
                        return int(EBData[2])
                    elif EBData[1]=='float':
                        return float(EBData[2])
                    else:
                        return EBData[2]
    return None
def SetTKAttrib(uiName,elementName,AttribName,attribValue):
    """Set the tkinter attribute value of the control.Parameter 1: interface class name, parameter 2: control name, parameter 3: attribname is the property name, and parameter 4: attribvalue is the data value."""
    global G_UIElementArray
    if uiName in G_UIElementArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        if AttribName in G_UIElementArray[uiName][elementName].configure().keys():
            G_UIElementArray[uiName][elementName][AttribName]=attribValue
def GetTKAttrib(uiName,elementName,AttribName):
    """Get the tkinter attribute value of the control.Parameter 1: interface class name, parameter 2: control name, parameter 3: attribname is property name."""
    global G_UIElementArray
    if uiName in G_UIElementArray:
        if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
            elementName = G_UIElementAlias[uiName][elementName]
        return G_UIElementArray[uiName][elementName].cget(AttribName)
def SetElementVisible(uiName,elementName,Visible):
    """Set the display or hide of the control"""
    if Visible == True:
        element = GetElement(uiName,elementName)
        if G_UIElementPlaceArray[uiName][elementName]["type"] == "pack":
            fill = G_UIElementPlaceArray[uiName][elementName]["fill"]
            side = G_UIElementPlaceArray[uiName][elementName]["side"]
            padx = G_UIElementPlaceArray[uiName][elementName]["padx"]
            pady = G_UIElementPlaceArray[uiName][elementName]["pady"]
            SetControlPack(uiName,elementName,fill,side,padx,pady)
        elif G_UIElementPlaceArray[uiName][elementName]["type"] == "grid":
            row = G_UIElementPlaceArray[uiName][elementName]["row"]
            column = G_UIElementPlaceArray[uiName][elementName]["column"]
            rowspan = G_UIElementPlaceArray[uiName][elementName]["rowspan"]
            columnspan = G_UIElementPlaceArray[uiName][elementName]["columnspan"]
            SetControlGrid(uiName,elementName,row,column,rowspan,columnspan)
        elif G_UIElementPlaceArray[uiName][elementName]["type"] == "place":
            x = 0
            if "relx" in G_UIElementPlaceArray[uiName][elementName]:
                x = G_UIElementPlaceArray[uiName][elementName]["relx"]
            else:
                x = G_UIElementPlaceArray[uiName][elementName]["x"]
            y = 0
            if "rely" in G_UIElementPlaceArray[uiName][elementName]:
                y = G_UIElementPlaceArray[uiName][elementName]["rely"]
            else:
                y = G_UIElementPlaceArray[uiName][elementName]["y"]
            w = 0
            if "relwidth" in G_UIElementPlaceArray[uiName][elementName]:
                w = G_UIElementPlaceArray[uiName][elementName]["relwidth"]
            else:
                w = G_UIElementPlaceArray[uiName][elementName]["width"]
            h = 0
            if "relheight" in G_UIElementPlaceArray[uiName][elementName]:
                h = G_UIElementPlaceArray[uiName][elementName]["relheight"]
            else:
                h = G_UIElementPlaceArray[uiName][elementName]["height"]
            SetControlPlace(uiName,elementName,x,y,w,h)
    else:
        element = GetElement(uiName,elementName)
        if G_UIElementPlaceArray[uiName][elementName]["type"] == "pack":
            element.pack_forget()
        elif G_UIElementPlaceArray[uiName][elementName]["type"] == "grid":
            element.grid_forget()
        elif G_UIElementPlaceArray[uiName][elementName]["type"] == "place":
            element.place_forget()
        G_UIElementPlaceArray[uiName][elementName]['visible'] = False
def IsElementVisible(uiName,elementName):
    """Get the display or hide of the control"""
    return G_UIElementPlaceArray[uiName][elementName]['visible']
def SetText(uiName,elementName,textValue):
    """Set the text of the control(Label、Button、Entry、Text、ComboBox, SpinBox).Parameter 1: interface class name, parameter 2: control name, parameter 3: text content."""
    global G_UIElementArray
    global G_UIElementVariableArray
    showtext = str("%s"%textValue)
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementVariableArray:
        if elementName in G_UIElementVariableArray[uiName]:
            G_UIElementVariableArray[uiName][elementName].set(showtext)
            return
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName == "root":
                G_UIElementArray[uiName][elementName].title(textValue)
            if elementName.find('Text_') >= 0:
                G_UIElementArray[uiName][elementName].delete('0.0',tkinter.END)
                G_UIElementArray[uiName][elementName].insert(tkinter.END,showtext)
            else:
                G_UIElementArray[uiName][elementName].configure(text=showtext)
def GetText(uiName,elementName):
    """Get the text of the control(Label、Button、Entry、Text、ComboBox, SpinBox).Parameter 1: interface class name, parameter 2: control name."""
    global G_UIElementArray
    global G_UIElementVariableArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('Text_') >= 0:
                return G_UIElementArray[uiName][elementName].get('0.0', tkinter.END)
            elif elementName.find('Spinbox_') >= 0:
                return str(G_UIElementArray[uiName][elementName].get())
            elif elementName.find('ComboBox_') >= 0:
                return str(G_UIElementArray[uiName][elementName].get())
            elif elementName.find('ListBox_') >= 0:
                currIndex = G_UIElementArray[uiName][elementName].curselection()
                if len(currIndex) > 0 and currIndex[0] >= 0:
                    return  G_UIElementArray[uiName][elementName].get(currIndex[0])
            else:
                if uiName in G_UIElementVariableArray:
                    if elementName in G_UIElementVariableArray[uiName]:
                        text = G_UIElementVariableArray[uiName][elementName].get()
                        return text
                return G_UIElementArray[uiName][elementName].cget('text')
    return str("")
def SetImage(uiName,elementName,imagePath):
    """Set the image of the control(Label、Button).Parameter 1: interface class name, parameter 2: control name, parameter 3: picture name."""
    global G_UIElementVariableArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if elementName.find('Label_') == 0 or elementName.find('Button_') == 0 :
        Control = GetElement(uiName,elementName)
        if Control != None:
            if uiName in G_UIElementUserDataArray:
                if elementName in G_UIElementUserDataArray[uiName]:
                    for EBData in G_UIElementUserDataArray[uiName][elementName]:
                        if EBData[0] == 'image':
                            EBData[1] = imagePath
                            from   PIL import Image,ImageTk
                            image=Image.open(imagePath).convert('RGBA')
                            image_Resize = image.resize((Control.winfo_width(), Control.winfo_height()),Image.ANTIALIAS)
                            EBData[2] = ImageTk.PhotoImage(image_Resize)
                            Control.configure(image = EBData[2])
                            return
            from   PIL import Image,ImageTk
            image=Image.open(imagePath).convert('RGBA')
            image_Resize = image.resize((Control.winfo_width(), Control.winfo_height()),Image.ANTIALIAS)
            EBData2 = ImageTk.PhotoImage(image_Resize)
            AddUserData(uiName,elementName,'image',imagePath,EBData2,0)
            Control.configure(image = EBData2)
def GetImage(uiName,elementName):
    """Get the image file of the control(Label、Button).Parameter 1: interface class name, parameter 2: control name."""
    global G_UIElementVariableArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if elementName.find('Label_') == 0 or elementName.find('Button_') == 0 :
        Control = GetElement(uiName,elementName)
        if Control != None:
            if uiName in G_UIElementUserDataArray:
                if elementName in G_UIElementUserDataArray[uiName]:
                    for EBData in G_UIElementUserDataArray[uiName][elementName]:
                        if EBData[0] == 'image':
                            return EBData[1]
    return str("")
def LoadImageToIconList(uiName,elementName,ItemName,imageFile):
    """load image file of control: parameter 1: interface class name, parameter 2: control name, parameter 3: tree item name, parameter 4: picture file """
    ResourcePath = os.path.join(os.getcwd(),"Resources")
    imagePath = os.path.join(ResourcePath,imageFile)
    if os.path.exists(imagePath) == True:
        image = ImageTk.PhotoImage(file = imagePath)
        G_UIElementIconArray[uiName][elementName][ItemName] = image
        return image
    return None
def AddItemText(uiName,elementName,text,lineIndex="end"):
    """add the text item content of the current listbox and ComboBox. Parameter 1: interface class name, parameter 2: control name, parameter 3: text content."""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('ComboBox_') >= 0:
                ValueArray = list(G_UIElementArray[uiName][elementName]['value'])
                if type(lineIndex)==type(1):
                    ValueArray.insert(lineIndex,text)
                else:
                   ValueArray.append(text)
                G_UIElementArray[uiName][elementName]['value'] = ValueArray
            elif elementName.find('ListBox_') >= 0:
                if type(lineIndex)==type(1):
                    G_UIElementArray[uiName][elementName].insert(lineIndex,text)
                else:
                    G_UIElementArray[uiName][elementName].insert(lineIndex, text)
def AddLineText(uiName,elementName,text,lineIndex="end"):
    """Add a line of text to the text control: parameter 1: interface class name, parameter 2: control name, parameter 3: text content, parameter 4: target line number """
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('Text_') >= 0:
                if type(lineIndex)==type(1):
                    G_UIElementArray[uiName][elementName].insert("%d.0"%(lineIndex+1), text)
                else:
                    G_UIElementArray[uiName][elementName].insert(lineIndex, text)
def AddTreeItem(uiName,elementName,itemText,parentItem="",insertItemText="end",values=(),iconImage="",tag=""):
    """Add tree item: parameter 1: interface class name, parameter 2: control name, parameter 3: text content, parameter 4: parent node, parameter 5: insert position item text, parameter 6: tree item value, parameter 7: icon file, parameter 8: tag name """
    global G_UIElementArray
    global G_UIElementIconArray
    Item = None
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                if iconImage != "":
                    ItemIcon = ImageTk.PhotoImage(file = iconImage)
                    Item = G_UIElementArray[uiName][elementName].insert(parentItem,insertItemText,itemText,text=itemText,values=values,image=ItemIcon,tag=tag)
                    G_UIElementIconArray[uiName][elementName][Item] = ItemIcon
                else:
                    Item = G_UIElementArray[uiName][elementName].insert(parentItem,insertItemText,itemText,text=itemText,values=values,tag=tag)
    return Item
def SetTreeItemText(uiName,elementName,item,text):
    """Set text of tree item"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                G_UIElementArray[uiName][elementName].item(item,text=text)
def SetTreeItemValue(uiName,elementName,item,values):
    """Set value of tree item"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                G_UIElementArray[uiName][elementName].item(item,values=values)
def SetTreeItemImage(uiName,elementName,item,iconImage=""):
    """Set the icon file of the tree item"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                ItemIcon = ImageTk.PhotoImage(file = iconImage)
                G_UIElementArray[uiName][elementName].item(item,image=ItemIcon)
                G_UIElementIconArray[uiName][elementName][Item] = ItemIcon
def ExpandTreeItem(uiName,elementName,item,expand=True):
    """Expand or shrink of the tree item"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                G_UIElementArray[uiName][elementName].item(item,open=expand)
def DelItemText(uiName,elementName,lineIndexOrText):
    """delete the text item contents of the current listbox and ComboBox. Parameter 1: interface class name, parameter 2: control name, parameter 3: text content."""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('ComboBox_') >= 0:
                ValueArray = list(G_UIElementArray[uiName][elementName]['value'])
                if type(lineIndexOrText)==type(1):
                    ValueArray.pop(lineIndexOrText)
                    G_UIElementArray[uiName][elementName]['value'] = ValueArray
                else:
                    ValueIndex = ValueArray.index(lineIndexOrText)
                    if ValueIndex >= 0:
                        ValueArray.pop(ValueIndex)
                    G_UIElementArray[uiName][elementName]['value'] = ValueArray
            elif elementName.find('ListBox_') >= 0:
                if type(lineIndexOrText)==type(1):
                    G_UIElementArray[uiName][elementName].delete(lineIndexOrText)
                else:
                    ValueArray = G_UIElementArray[uiName][elementName].get(0,tkinter.END)
                    ValueIndex = ValueArray.index(lineIndexOrText)
                    if ValueIndex >= 0:
                        G_UIElementArray[uiName][elementName].delete(ValueIndex)
def DelLineText(uiName,elementName,text,lineIndex="end"):
    """Delete the specified line of text for the text control: parameter 1: interface class name, parameter 2: control name, parameter 3: number of lines"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('Text_') >= 0:
                if type(lineIndex)==type(1):
                    G_UIElementArray[uiName][elementName].delete("%d.0,%d.end"%((lineIndex+1),(lineIndex+1)))
                else:
                    G_UIElementArray[uiName][elementName].delete("%s.0,%s.end"%(lineIndex,lineIndex))
def DelTreeItem(uiName,elementName,item):
    """Delete tree item"""
    global G_UIElementArray
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    if uiName in G_UIElementArray:
        if elementName in G_UIElementArray[uiName]:
            if elementName.find('TreeView_') >= 0:
                G_UIElementArray[uiName][elementName].delete(item)
def SetSelectIndex(uiName,elementName,index):
    """Set the selected index of the combobox or listbox.Parameter 1: interface class name, parameter 2: control name, parameter 3: index value."""
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    Control = GetElement(uiName,elementName)
    if Control != None:
        if elementName.find('ComboBox_') == 0 :
            Control.current(index)
        elif elementName.find('ListBox_') == 0 :
            Control.select_set(index)
def GetSelectIndex(uiName,elementName):
    """Get the selected index of the combobox or listbox.Parameter 1: interface class name, parameter 2: control name."""
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    Control = GetElement(uiName,elementName)
    if Control != None:
        if elementName.find('ComboBox_') == 0 :
            return Control.current()
        elif elementName.find('ListBox_') == 0 :
            currIndex = Control.curselection()
            if len(currIndex) > 0 and currIndex[0] >= 0:
                return currIndex[0]
    return -1
def InitElementData(uiName):
    """Initialize all user binding data without manual call.Parameter 1: interface class name."""
    global G_UIElementUserDataArray
    if uiName in G_UIElementUserDataArray:
        for elementName in G_UIElementUserDataArray[uiName].keys():
            for EBData in G_UIElementUserDataArray[uiName][elementName]:
                if EBData[3] == 1:
                    SetText(uiName,elementName,EBData[2])
                    SetText(uiName,elementName,EBData[2])
def InitElementStyle(uiName,Style):
    """Initialize all control style without manual call.Parameter 1: interface class name; parameter 2: style name."""
    StyleArray = ReadStyleFile(Style+".py")
    global G_UIElementArray
    if uiName in G_UIElementArray:
        Root = GetElement(uiName,'root')
        TFormKey = '.TForm'
        if TFormKey in StyleArray:
            if 'background' in StyleArray[TFormKey]:
                Root['background'] = StyleArray[TFormKey]['background']
        for elementName in G_UIElementArray[uiName].keys():
            Widget = G_UIElementArray[uiName][elementName]
            try:
                if  Widget.winfo_exists() == 1:
                    WinClass = Widget.winfo_class()
                    StyleName = ".T"+WinClass
                    for attribute in StyleArray[StyleName].keys():
                        Widget[attribute] = StyleArray[StyleName][attribute]
            except BaseException:
                continue
def GetInputDataArray(uiName):
    """Get all the entry data of an interface.Parameter 1: interface class name."""
    global G_UIElementArray
    global G_UIInputDataArray
    global G_UIElementVariableArray
    G_UIInputDataArray.clear()
    if uiName in G_UIElementArray:
        for elementName in G_UIElementArray[uiName].keys():
            G_UIInputDataArray[elementName] = []
            Widget = G_UIElementArray[uiName][elementName]
            if elementName.find('Text_') >= 0:
                content = Widget.get('0.0', tkinter.END)
                G_UIInputDataArray[elementName].append(content)
            elif elementName.find('Entry_') >= 0:
                content = G_UIElementVariableArray[uiName][elementName].get()
                G_UIInputDataArray[elementName].append(content)
    if uiName in G_UIElementVariableArray:
        for elementName in G_UIElementVariableArray[uiName].keys():
           if elementName.find('Group_') >= 0:
                ElementIntValue = G_UIElementVariableArray[uiName][elementName].get()
                G_UIInputDataArray[elementName] = []
                G_UIInputDataArray[elementName].append(ElementIntValue)
    return G_UIInputDataArray
def CenterDlg(uiName,popupDlg,dw=0,dh=0):
    """Center a pop-up interface dialog box.Parameter 1: interface class name, parameter 2: dialog form, parameter 3: form width, parameter 4: form height."""
    if dw == 0:
        dw = popupDlg.winfo_width()
    if dh == 0:
        dh = popupDlg.winfo_height()
    root = GetElement(uiName,'root')
    if root != None and popupDlg != root:
       sw = root.winfo_width()
       sh = root.winfo_height()
       sx = root.winfo_x()
       sy = root.winfo_y()
       popupDlg.geometry('%dx%d+%d+%d'%(dw,dh,sx+(sw-dw)/2,sy+(sh-dh)/2))
    else:
       import ctypes
       user32 = ctypes.windll.user32
       sw = user32.GetSystemMetrics(0)
       sh = user32.GetSystemMetrics(1)
       sx = 0
       sy = 0
       popupDlg.geometry('%dx%d+%d+%d'%(dw,dh,sx+(sw-dw)/2,sy+(sh-dh)/2))
def SetRoundedRectangle(control,WidthEllipse=20,HeightEllipse=20):
    """The rounded property of the control is called in the interface Layout Pyfile, but because the interface has not been created, it is necessary to call ShowRoundedRectangle two times later. Note: this function does not cross platform.Parameter 1: control, parameter 2: fillet width, parameter 3: fillet height."""
    if control != None:
       control.after(10, lambda: ShowRoundedRectangle(control,WidthEllipse,HeightEllipse))
def ShowRoundedRectangle(control,WidthEllipse,HeightEllipse):
    """Set the fillet property of the control immediately.Note: this function does not cross platform.Parameter 1: control, parameter 2: fillet width, parameter 3: fillet height."""
    import win32gui
    HRGN = win32gui.CreateRoundRectRgn(0,0,control.winfo_width(),control.winfo_height(),WidthEllipse,HeightEllipse)
    win32gui.SetWindowRgn(control.winfo_id(), HRGN,1)
def SetTransparencyFunction(root,alpha):
    """Set the transparent value of the form. Note: this feature does not cross platform."""
    if root != None:
        try :
            import ctypes
            from ctypes import windll
            hwnd = windll.user32.GetParent(root.winfo_id())
            _winlib = ctypes.windll.user32
            style = _winlib.GetWindowLongA( hwnd, 0xffffffec ) | 0x00080000
            _winlib.SetWindowLongA( hwnd, 0xffffffec, style )
            _winlib.SetLayeredWindowAttributes( hwnd, 0, alpha, 2 )
        except ImportError:
            pass
def ExpandAllTreeItem(targetTree,isOpen,parentItem = None):
    """Expand or close tree items。"""
    ParentItemArray = [parentItem]
    if parentItem == None:
        ParentItemArray = targetTree.get_children()
    for Item in ParentItemArray:
        targetTree.item(Item,open=isOpen)
        for childItem in targetTree.get_children(Item):
            targetTree.item(childItem,open=isOpen)
            ExpandAllTreeItem(targetTree,isOpen,childItem)
def MessageBox(text):
    """Pop up a message dialog box.Parameter 1: the dialog box displays text."""
    tkinter.messagebox.showwarning('info',text)
def InputBox(title,text):
    """Pop up a input dialog box.Parameter 1: dialog box title text, parameter 2: dialog box default box input text."""
    res = tkinter.simpledialog.askstring(title,'Input Box',initialvalue=text)
    return res
def AskBox(title,text):
    """Pop up a question dialog box,You need choose yes or no.Parameter 1: dialog title text, parameter 2: dialog display text."""
    res = tkinter.messagebox.askyesno(title,text)
    return res
def WalkAllResFiles(parentPath,alldirs=True,extName=None):
    """Returns all the files in the directory."""
    ResultFilesArray = []
    if os.path.exists(parentPath) == True:
        for fileName in os.listdir(parentPath):
            if '__pycache__' not in fileName:
                if '.git' not in fileName:
                    newPath = parentPath +'\\'+ fileName
                    if os.path.isdir(newPath):
                        if extName == None:
                           ResultFilesArray.append(newPath)
                        if alldirs == True:
                            ResultFilesArray.extend(WalkAllResFiles(newPath,alldirs,extName))
                    else:
                        if extName == None:
                            ResultFilesArray.append(newPath)
                        else:
                            file_extension = os.path.splitext(fileName)[1].replace('.','')
                            file_extension_lower = file_extension.lower().strip()
                            file_extName_lower = extName.lower().strip()
                            if file_extension_lower == file_extName_lower:
                                ResultFilesArray.append(newPath)
    return ResultFilesArray
def EventFunction_Adaptor(fun,  **params):
    """Redefine the event response function to have the specified parameter."""
    return lambda event, fun=fun, params=params: fun(event, **params)
def MenuFunction_Adaptor(fun,  **params):
    """Redefine the event response function to have the specified parameter."""
    return lambda event, fun=fun, params=params: fun(**params)
def SetControlPack(uiName,elementName,fill,side,padx,pady):
    """Set the packaging layout of the control. Parameter 1: interface class name, parameter 2: control name, parameter 3: filling method, parameter 4: orientation, parameter 5: horizontal margin, parameter 6: vertical margin."""
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    Control = GetElement(uiName,elementName)
    if Control != None:
        Control.pack(fill = fill,side = side,padx = padx,pady = pady)
        PlaceDictory = {}
        PlaceDictory["type"] = "pack"
        PlaceDictory["fill"] = fill
        PlaceDictory["side"] = side
        PlaceDictory["padx"] = padx
        PlaceDictory["pady"] = pady
        PlaceDictory["visible"] = True
        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
def SetControlGrid(uiName,elementName,row,column,rowspan,columnspan):
    """Set the table layout of the control. Parameter 1: interface class name, parameter 2: control name, parameter 3: row position, parameter 4: column position, parameter 5: number of merged rows, parameter 6: number of merged columns."""
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    Control = GetElement(uiName,elementName)
    if Control != None:
        Control.grid(row = row,column = column,rowspan = rowspan,columnspan = columnspan)
        PlaceDictory = {}
        PlaceDictory["type"] = "grid"
        PlaceDictory["row"] = row
        PlaceDictory["column"] = column
        PlaceDictory["rowspan"] = rowspan
        PlaceDictory["columnspan"] = columnspan
        PlaceDictory["visible"] = True
        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
def SetControlPlace(uiName,elementName,x,y,w,h):
    """Sets the absolute or relative position of the control. Parameter 1: interface class name, parameter 2: control name, parameter 3: x position, parameter 4: y position, parameter 5: width, parameter 6: height."""
    if uiName in G_UIElementAlias.keys() and elementName in G_UIElementAlias[uiName].keys():
        elementName = G_UIElementAlias[uiName][elementName]
    Control = GetElement(uiName,elementName)
    if Control != None:
        if type(x) == type(1.0):
            if type(y) == type(1.0):
                if type(w) == type(1.0):
                    if type(h) == type(1.0):
                        Control.place(relx=x,rely=y,relwidth=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(relx=x,rely=y,relwidth=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                else:
                    if type(h) == type(1.0):
                        Control.place(relx=x,rely=y,width=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(relx=x,rely=y,width=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
            else:
                if type(w) == type(1.0):
                    if type(h) == type(1.0):
                        Control.place(relx=x,y=y,relwidth=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(relx=x,y=y,relwidth=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                else:
                    if type(h) == type(1.0):
                        Control.place(relx=x,y=y,relwidth=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(relx=x,y=y,relwidth=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["relx"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
        else:
            if type(y) == type(1.0):
                if type(w) == type(1.0):
                    if type(h) == type(1.0):
                        Control.place(x=x,rely=y,relwidth=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(x=x,rely=y,relwidth=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                else:
                    if type(h) == type(1.0):
                        Control.place(x=x,rely=y,width=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(x=x,rely=y,width=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["rely"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
            else:
                if type(w) == type(1.0):
                    if type(h) == type(1.0):
                        Control.place(x=x,y=y,relwidth=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(x=x,y=y,relwidth=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["relwidth"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                else:
                    if type(h) == type(1.0):
                        Control.place(x=x,y=y,width=w,relheight=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["relheight"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
                    else:
                        Control.place(x=x,y=y,width=w,height=h)
                        PlaceDictory = {}
                        PlaceDictory["type"] = "place"
                        PlaceDictory["x"] = x
                        PlaceDictory["y"] = y
                        PlaceDictory["width"] = w
                        PlaceDictory["height"] = h
                        PlaceDictory["visible"] = True
                        G_UIElementPlaceArray[uiName][elementName]=PlaceDictory
def BuildChart(charName,uiName,parentWidget,elementName):
    """Sin"""
    f = Figure(figsize=(2, 2), dpi=100)
    axs = f.add_axes([0, 0, 1, 1], frameon=False)
    canvas = FigureCanvasTkAgg(f, master=parentWidget)
    Register(uiName, 'Canvas_plot', canvas)
    Register(uiName, 'Canvas_axs', axs)
    #canvas.show()
    canvas.draw()

    AddUserData(uiName,elementName,'ChartName','string',charName,0)
    AddUserData(uiName,elementName,'ChartFigure','figure',f,0)
    return canvas.get_tk_widget()

class WindowDraggable():
    """Define a window class that can drag, move and drag the size of the border."""
    def __init__(self,widget,bordersize = 6,bordercolor = '#444444'):
        self.widget = widget
        widget.bind('<Enter>',self.Enter)
        widget.bind('<Motion>',self.Motion)
        widget.bind('<Leave>',self.Leave)
        widget.bind('<ButtonPress-1>',self.StartDrag)
        widget.bind('<ButtonRelease-1>',self.StopDrag)
        widget.bind('<B1-Motion>',self.MoveDragPos)
        self.bordersize = bordersize
        self.bordercolor = bordercolor
        self.top_drag = None
        self.left_drag = None
        self.right_drag = None
        self.bottom_drag = None
        self.topleft_drag = None
        self.bottomleft_drag = None
        self.topright_drag = None
        self.bottomright_drag = None
        widget.after(10, lambda: self.ShowWindowIcoToBar(widget))
    def ShowWindowIcoToBar(self,widget):
        GWL_EXSTYLE=-20
        WS_EX_APPWINDOW=0x00040000
        WS_EX_TOOLWINDOW=0x00000080
        from ctypes import windll
        hwnd = windll.user32.GetParent(widget.winfo_id())
        style = windll.user32.GetWindowLongPtrW(hwnd, GWL_EXSTYLE)
        style = style & ~WS_EX_TOOLWINDOW
        style = style | WS_EX_APPWINDOW
        res = windll.user32.SetWindowLongPtrW(hwnd, GWL_EXSTYLE, style)
        widget.wm_withdraw()
        widget.after(10, lambda: widget.wm_deiconify())
    def Enter(self,event):
        if self.widget == event.widget or event.widget.winfo_class() =="Canvas":
            formx = self.widget.winfo_x()
            formy = self.widget.winfo_y()
            formw = self.widget.winfo_width()
            formh = self.widget.winfo_height()
            x = event.x_root - formx
            y = event.y_root - formy
    def Motion(self,event):
        if self.widget == event.widget or event.widget.winfo_class() =="Canvas":
            formx = self.widget.winfo_x()
            formy = self.widget.winfo_y()
            formw = self.widget.winfo_width()
            formh = self.widget.winfo_height()
            x = event.x_root - formx
            y = event.y_root - formy
            if ((x >= 0) and (x <= self.bordersize) and (y >= 0) and (y <= self.bordersize)):
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder_TL)
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder_TL)
                self.top_drag.place(x = 0,y = 0,width = formw,height = self.bordersize)
                self.top_drag.configure(bg = self.bordercolor)
                self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = formh)
                self.left_drag.configure(bg = self.bordercolor)
            if ((y >= 0) and (y <= self.bordersize)):
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_V1)
                self.top_drag.bind('<Motion>',self.MotionDragBorder)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder)
                self.top_drag.place(x = 0,y = 0,width = formw,height = self.bordersize)
                self.top_drag.configure(bg = self.bordercolor)
            if ((y >= (formh - self.bordersize)) and (y <= formh)):
                if self.bottom_drag == None:
                    self.bottom_drag = tkinter.Label(self.widget)
                self.bottom_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.bottom_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.bottom_drag.bind('<B1-Motion>',self.MoveDragSize_V2)
                self.bottom_drag.bind('<Motion>',self.MotionDragBorder)
                self.bottom_drag.bind('<Leave>',self.LeaveDragBorder)
                self.bottom_drag.place(x = 0,y = (formh - self.bordersize),width = formw,height = self.bordersize)
                self.bottom_drag.configure(bg = self.bordercolor)
            if ((x >= 0 ) and (x <= self.bordersize)):
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_H1)
                self.left_drag.bind('<Motion>',self.MotionDragBorder)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder)
                self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = formh)
                self.left_drag.configure(bg = self.bordercolor)
            if ((x >= (formw - self.bordersize)) and (x <= formw)):
                if self.right_drag == None:
                    self.right_drag = tkinter.Label(self.widget)
                self.right_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.right_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.right_drag.bind('<B1-Motion>',self.MoveDragSize_H2)
                self.right_drag.bind('<Motion>',self.MotionDragBorder)
                self.right_drag.bind('<Leave>',self.LeaveDragBorder)
                self.right_drag.place(x = (formw - self.bordersize),y = 0,width = self.bordersize,height = formh)
                self.right_drag.configure(bg = self.bordercolor)
    def Leave(self,event):
        if self.widget == event.widget or event.widget.winfo_class() =="Canvas":
            pass
    def StartDrag(self,event):
        self.x = event.x_root
        self.y = event.y_root
    def StopDrag(self,event):
        self.x = None
        self.y = None
        self.widget.configure(cursor='arrow')
    def MoveDragPos(self,event):
        if self.widget == event.widget or event.widget.winfo_class() =="Canvas":
            formx = self.widget.winfo_x()
            formy = self.widget.winfo_y()
            formw = self.widget.winfo_width()
            formh = self.widget.winfo_height()
            x = event.x_root - formx
            y = event.y_root - formy
            deltaX = event.x_root - self.x
            deltaY = event.y_root - self.y
            newX = self.widget.winfo_x() + deltaX
            newY = self.widget.winfo_y() + deltaY
            geoinfo = str('%dx%d+%d+%d'%(self.widget.winfo_width(),self.widget.winfo_height(),newX,newY))
            self.widget.geometry(geoinfo)
            self.x = event.x_root
            self.y = event.y_root
    def MoveDragSize_H1(self,event):
        deltaX = event.x_root - self.x
        formx = self.widget.winfo_x() + deltaX
        newW = self.widget.winfo_width() - deltaX
        geoinfo = str('%dx%d+%d+%d'%(newW,self.widget.winfo_height(),formx,self.widget.winfo_y()))
        self.widget.geometry(geoinfo)
        self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = self.widget.winfo_height())
        self.x = event.x_root
        self.widget.configure(cursor='plus')
    def MoveDragSize_H2(self,event):
        deltaX = event.x_root - self.x
        formw = self.widget.winfo_width()
        formh = self.widget.winfo_height()
        newW = self.widget.winfo_width() + deltaX
        geoinfo = str('%dx%d+%d+%d'%(newW,self.widget.winfo_height(),self.widget.winfo_x(),self.widget.winfo_y()))
        self.widget.geometry(geoinfo)
        self.right_drag.place(x = newW-self.bordersize,y = 0,width = self.bordersize,height = formh)
        self.x = event.x_root
        self.widget.configure(cursor='plus')
    def MoveDragSize_V1(self,event):
        deltaY = event.y_root - self.y
        formy = self.widget.winfo_y() + deltaY
        newH = self.widget.winfo_height() - deltaY
        geoinfo = str('%dx%d+%d+%d'%(self.widget.winfo_width() ,newH,self.widget.winfo_x(),formy))
        self.widget.geometry(geoinfo)
        self.top_drag.place(x = 0,y = 0,width = self.widget.winfo_width(),height = self.bordersize)
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def MoveDragSize_V2(self,event):
        deltaY = event.y_root - self.y
        newH = self.widget.winfo_height() + deltaY
        geoinfo = str('%dx%d+%d+%d'%(self.widget.winfo_width(),newH,self.widget.winfo_x(),self.widget.winfo_y()))
        self.widget.geometry(geoinfo)
        self.bottom_drag.place(x = 0,y = (newH - self.bordersize),width = self.widget.winfo_width(),height = self.bordersize)
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def MotionDragBorder(self,event):
        formx = self.widget.winfo_x()
        formy = self.widget.winfo_y()
        formw = self.widget.winfo_width()
        formh = self.widget.winfo_height()
        x = event.x_root - formx
        y = event.y_root - formy
        if event.widget == self.left_drag:
            if y >=0 and y <= self.bordersize:
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.place(x = 0,y = 0,width = formw,height = self.bordersize)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder_TL)
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder_TL)
            if y >=(formh-self.bordersize) and y <= formh:
                if self.bottom_drag == None:
                    self.bottom_drag = tkinter.Label(self.widget)
                self.bottom_drag.place(x = 0,y = formh-self.bordersize,width = formw,height = self.bordersize)
                self.bottom_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.bottom_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.bottom_drag.bind('<B1-Motion>',self.MoveDragSize_BL)
                self.bottom_drag.bind('<Leave>',self.LeaveDragBorder_BL)
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_BL)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder_BL)
        if event.widget == self.right_drag:
            if y >=0 and y <= self.bordersize:
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.place(x = 0,y = 0,width = formw,height = self.bordersize)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_TR)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder_TR)
                if self.right_drag == None:
                    self.right_drag = tkinter.Label(self.widget)
                self.right_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.right_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.right_drag.bind('<B1-Motion>',self.MoveDragSize_TR)
                self.right_drag.bind('<Leave>',self.LeaveDragBorder_TR)
            if y >=(formh-self.bordersize) and y <= formh:
                if self.bottom_drag == None:
                    self.bottom_drag = tkinter.Label(self.widget)
                self.bottom_drag.place(x = 0,y = formh-self.bordersize,width = formw,height = self.bordersize)
                self.bottom_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.bottom_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.bottom_drag.bind('<B1-Motion>',self.MoveDragSize_BR)
                self.bottom_drag.bind('<Leave>',self.LeaveDragBorder_BR)
                if self.right_drag == None:
                    self.right_drag = tkinter.Label(self.widget)
                self.right_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.right_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.right_drag.bind('<B1-Motion>',self.MoveDragSize_BR)
                self.right_drag.bind('<Leave>',self.LeaveDragBorder_BR)
        if event.widget == self.top_drag:
            if x >=0 and x <= self.bordersize:
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder_TL)
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = formh)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_TL)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder_TL)
            if x >=(formw-self.bordersize) and x <= formw:
                if self.top_drag == None:
                    self.top_drag = tkinter.Label(self.widget)
                self.top_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.top_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.top_drag.bind('<B1-Motion>',self.MoveDragSize_TR)
                self.top_drag.bind('<Leave>',self.LeaveDragBorder_TR)
                if self.right_drag == None:
                    self.right_drag = tkinter.Label(self.widget)
                self.right_drag.place(x = formw-self.bordersize,y = 0,width = self.bordersize,height = formh)
                self.right_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.right_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.right_drag.bind('<B1-Motion>',self.MoveDragSize_TR)
                self.right_drag.bind('<Leave>',self.LeaveDragBorder_TR)
        if event.widget == self.bottom_drag:
            if x >=0 and x <= self.bordersize:
                if self.bottom_drag == None:
                    self.bottom_drag = tkinter.Label(self.widget)
                self.bottom_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.bottom_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.bottom_drag.bind('<B1-Motion>',self.MoveDragSize_BL)
                self.bottom_drag.bind('<Leave>',self.LeaveDragBorder_BL)
                if self.left_drag == None:
                    self.left_drag = tkinter.Label(self.widget)
                self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = formh)
                self.left_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.left_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.left_drag.bind('<B1-Motion>',self.MoveDragSize_BL)
                self.left_drag.bind('<Leave>',self.LeaveDragBorder_BL)
            if x >=(formw-self.bordersize) and x <= formw:
                if self.bottom_drag == None:
                    self.bottom_drag = tkinter.Label(self.widget)
                self.bottom_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.bottom_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.bottom_drag.bind('<B1-Motion>',self.MoveDragSize_BR)
                self.bottom_drag.bind('<Leave>',self.LeaveDragBorder_BR)
                if self.right_drag == None:
                    self.right_drag = tkinter.Label(self.widget)
                self.right_drag.place(x = formw-self.bordersize,y = 0,width = self.bordersize,height = formh)
                self.right_drag.bind('<ButtonPress-1>',self.StartDrag)
                self.right_drag.bind('<ButtonRelease-1>',self.StopDrag)
                self.right_drag.bind('<B1-Motion>',self.MoveDragSize_BR)
                self.right_drag.bind('<Leave>',self.LeaveDragBorder_BR)
    def LeaveDragBorder(self,event):
        event.widget.place_forget()
    def MoveDragSize_TL(self,event):
        deltaX = event.x_root - self.x
        deltaY = event.y_root - self.y
        formx = self.widget.winfo_x() + deltaX
        newW = self.widget.winfo_width() - deltaX
        formy = self.widget.winfo_y() + deltaY
        newH = self.widget.winfo_height() - deltaY
        geoinfo = str('%dx%d+%d+%d'%(newW,newH,formx,formy))
        self.widget.geometry(geoinfo)
        self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = self.widget.winfo_height())
        self.top_drag.place(x = 0,y = 0,width = self.widget.winfo_width(),height = self.bordersize)
        self.x = event.x_root
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def LeaveDragBorder_TL(self,event):
        self.left_drag.place_forget()
        self.top_drag.place_forget()
        self.widget.configure(cursor='arrow')
    def MoveDragSize_TR(self,event):
        deltaX = event.x_root - self.x
        deltaY = event.y_root - self.y
        formx = self.widget.winfo_x()
        newW = self.widget.winfo_width() + deltaX
        formy = self.widget.winfo_y() + deltaY
        newH = self.widget.winfo_height() - deltaY
        geoinfo = str('%dx%d+%d+%d'%(newW,newH,formx,formy))
        self.widget.geometry(geoinfo)
        self.right_drag.place(x = newW-self.bordersize,y = 0,width = self.bordersize,height = self.widget.winfo_height())
        self.top_drag.place(x = 0,y = 0,width = self.widget.winfo_width(),height = self.bordersize)
        self.x = event.x_root
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def LeaveDragBorder_TR(self,event):
        self.right_drag.place_forget()
        self.top_drag.place_forget()
        self.widget.configure(cursor='arrow')
    def MoveDragSize_BL(self,event):
        deltaX = event.x_root - self.x
        deltaY = event.y_root - self.y
        formx = self.widget.winfo_x() + deltaX
        newW = self.widget.winfo_width() - deltaX
        formy = self.widget.winfo_y()
        newH = self.widget.winfo_height() + deltaY
        geoinfo = str('%dx%d+%d+%d'%(newW,newH,formx,formy))
        self.widget.geometry(geoinfo)
        self.left_drag.place(x = 0,y = 0,width = self.bordersize,height = self.widget.winfo_height())
        self.bottom_drag.place(x = 0,y = newH-self.bordersize,width = self.widget.winfo_width(),height = self.bordersize)
        self.x = event.x_root
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def LeaveDragBorder_BL(self,event):
        self.left_drag.place_forget()
        self.bottom_drag.place_forget()
        self.widget.configure(cursor='arrow')
    def MoveDragSize_BR(self,event):
        deltaX = event.x_root - self.x
        deltaY = event.y_root - self.y
        formx = self.widget.winfo_x()
        newW = self.widget.winfo_width() + deltaX
        formy = self.widget.winfo_y()
        newH = self.widget.winfo_height() + deltaY
        geoinfo = str('%dx%d+%d+%d'%(newW,newH,formx,formy))
        self.widget.geometry(geoinfo)
        self.right_drag.place(x = newW-self.bordersize,y = 0,width = self.bordersize,height = self.widget.winfo_height())
        self.bottom_drag.place(x = 0,y = newH-self.bordersize,width = self.widget.winfo_width(),height = self.bordersize)
        self.x = event.x_root
        self.y = event.y_root
        self.widget.configure(cursor='plus')
    def LeaveDragBorder_BR(self,event):
        self.right_drag.place_forget()
        self.bottom_drag.place_forget()
        self.widget.configure(cursor='arrow')
def SetRootRoundRectangle(canvas,x1, y1, x2, y2, radius=25,**kwargs):
    """Use Tkinter to set window fillets and support cross platform. Parameter 1: Canvas control, parameter 2: upper left x position, parameter 3: upper left y position, parameter 4: lower right x position, parameter 5: lower right y position, parameter 6: fillet radius."""
    points = [x1+radius, y1,
              x1+radius, y1,
              x2-radius, y1,
              x2-radius, y1,
              x2, y1,
              x2, y1+radius,
              x2, y1+radius,
              x2, y2-radius,
              x2, y2-radius,
              x2, y2,
              x2-radius, y2,
              x2-radius, y2,
              x1+radius, y2,
              x1+radius, y2,
              x1, y2,
              x1, y2-radius,
              x1, y2-radius,
              x1, y1+radius,
              x1, y1+radius,
              x1, y1]
    return canvas.create_polygon(points, smooth=True, **kwargs)
def ReadFromFile(filePath):
    """Read content from file.Parameter 1: file path."""
    content = None
    if filePath != None:
        if os.path.exists(filePath) == True:
            f = open(filePath,mode='r',encoding='utf-8')
            if f != None:
                content = f.read()
                f.close()
    return content
def WriteToFile(filePath,content):
    """Writing content to a file.Parameter 1: file path, parameter 2: written content."""
    if filePath != None:
        f = open(filePath,mode='w',encoding='utf-8')
        if f != None:
            if content != None:
                f.write(content)
            f.close()
            return True
    return False
def ReadStyleFile(filePath):
    """Read style file.Parameter 1: file path."""
    StyleArray = {}
    if len(filePath)==0 :
        return StyleArray
    if os.path.exists(filePath) == False:
        return StyleArray
    f = open(filePath,encoding='utf-8')
    line =""
    while True:
        line = f.readline()
        if not line:
            break
        text = line.strip()
        if not text:
            continue
        if text.find('style = tkinter.ttk.Style()') >= 0:
            continue
        if text.find('style.configure(') >= 0:
            splitarray1 = text.partition('style.configure(')
            stylename = None
            splitarray2 = None
            if splitarray1[2].find(',') >= 0:
                splitarray2 = splitarray1[2].partition(',')
                stylename = splitarray2[0].replace('"','')
            else:
                splitarray2 = splitarray1[2].partition(')')
                stylename = splitarray2[0].replace('"','')
            sytleValueText = splitarray2[2]
            fontindex_begin = sytleValueText.find('font=(')
            fontindex_end = fontindex_begin
            StyleArray[stylename] = {}
            othertext = sytleValueText
            if fontindex_begin >= 0:
                fontindex_end = sytleValueText.find(')')
                fonttext = sytleValueText[fontindex_begin+6:fontindex_end]
                fontsplitarray = fonttext.split(',')
                StyleArray[stylename]['font'] = tkinter.font.Font(family=fontsplitarray[0].replace('"','').strip(), size=int(fontsplitarray[1].replace('"','').strip()),weight=fontsplitarray[2].replace('"','').strip())
                othertext = sytleValueText[0:fontindex_begin] + sytleValueText[fontindex_end+1:-1]
            else:
                splitarray4 = sytleValueText.partition(')')
                othertext = splitarray4[0]
            splitarray3 = othertext.split(',')
            for stylecfgtext in splitarray3:
                if stylecfgtext.find('=') > 0:
                    splitarray4 = stylecfgtext.partition('=')
                    key = splitarray4[0].replace('"','').strip()
                    value = splitarray4[2].replace('"','').strip()
                    StyleArray[stylename][key] = value
            continue
        if text.find('style.map(') >= 0:
            continue
    f.close()
    return StyleArray
