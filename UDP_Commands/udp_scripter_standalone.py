"""
Created on Fri Nov 20 11:48:57 2020

@author: User
"""

import sys
import re
import numpy as np
import scipy.signal as sps
import matplotlib.pyplot as plt
from matplotlib import rcParams
import threading
import queue
from multiprocessing import Process, Manager, Queue
import socket
from pyqtgraph.Qt import QtGui, QtCore
import pyqtgraph as pg

from sts_class_udp_data import get_data_udp
from sts_class_serial_data import get_data_tcp

rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = ['Arial']

sys.path.append("..")


def clean_file_string(inpstring):

    content = re.sub('[ \t]+', ' ', inpstring)
    pall = [line for line in content.split('\n') if line.strip() != '']
    retstrlist = [word for word in pall if not word.startswith('#')]

    return retstrlist


def runUDPcommands(commandStringRaw, UDP_IP_ADDRESS, UDP_PORT_NOs):

    commandString = clean_file_string(commandStringRaw)

    myudp = get_data_udp(UDP_IP_ADDRESS, int(UDP_PORT_NOs))

    N = len(commandString)

    print(N, commandString)

    for k in range(N):

        myudp.initiate_new_connection()

        try:
            statusx = myudp.write_server_command_beta(commandString[k])
            print('Command no: '+str(k)+': ' +
                  commandString[k]+': '+'Response is --> '+statusx)
        except:
            print('Command no: '+str(k)+': '+commandString[k]+': '+'Failed')

    del myudp

    return

# This function is responsible for displaying the data
# it is run in its own process to liberate main process


def display(name, q):
    app2 = QtGui.QApplication([])

    win2 = pg.GraphicsWindow(title="Basic plotting examples")
    win2.resize(1000, 600)
    win2.setWindowTitle('pyqtgraph example: Plotting')
    p2 = win2.addPlot(title="Updating plot")
    curve = p2.plot(pen='y')

    x_np = []
    y_np = []

    def updateInProc(curve, q, x, y):
        item = q.get()
        x.append(item[0])
        y.append(item[1])
        curve.setData(x, y)

    timer = QtCore.QTimer()
    timer.timeout.connect(lambda: updateInProc(curve, q, x_np, y_np))
    timer.start(50)

    QtGui.QApplication.instance().exec_()


def tcp_data_receive(mytcp, samples, Nrx, Nramp, sfact):

    resR = mytcp.get_frame_module_byes()

    print('Length of resR = {}'.format(len(resR)))

    xff_uo, x2d = mytcp.bytedata_to_npy_wrapper(
        resR, samples, Nrx, Nramp, sfact)

    data = xff_uo.reshape(samples, Nramp, Nrx)
    data = np.transpose(data, (0, 2, 1))  # Samples x Rx x Ramp

    q.put(data)

    print('Queue size is {}'.format(q.qsize()))

    # plt.clf()

    # win = sps.blackmanharris(samples + 1)[:-1]

    # data_win = data * win[:,None,None]
    # data_f = np.fft.fft(data_win, axis=0)/(32768*samples)

    # plt.plot(20*np.log10(np.abs(data_f[:,:,0][0:512])))
    # plt.legend(['RX1', 'RX2', 'RX3', 'RX4'])
    # plt.grid()

    return


class ClientThread(threading.Thread):

    def __init__(self, ip, port):
        threading.Thread.__init__(self)

        self.data_flag = 'int16'

        self.Nramp = 32
        self.samples = 1024
        self.Nrx = 4
        self.sfact = 1
        self.Nbytes = 65535
        self.s = socket.socket()

        self.ip = ip
        self.port = port

        self.mytcp = get_data_tcp(
            self.ip, self.port, self.data_flag)  # tcp object

        if (self.data_flag == 'full'):
            dt = np.dtype(np.float32)
            self.dt = dt.newbyteorder('L')
        elif (self.data_flag == 'half'):  # Altera does FFT, data received is fft flat32
            dt = np.dtype(np.float16)
            self.dt = dt.newbyteorder('L')
        elif (self.data_flag == 'compr'):  # PC does FFT, data received is time series int
            dt = np.dtype(np.uint8)
            self.dt = dt.newbyteorder('L')
        elif (self.data_flag == 'int16'):
            dt = np.dtype(np.int16)
            self.dt = dt.newbyteorder('L')

        print("[+] New server socket thread started for " + ip + ":" + str(port))

    def run(self):
        while True:
            tcp_data_receive(self.mytcp, self.samples,
                             self.Nrx, self.Nramp, self.sfact)


###########################################################################
if __name__ == "__main__":

    UDP_IP_ADDRESS, UDP_PORT_NOs = '192.168.1.148', '8888'

    q = Queue()

    try:
        script_file = sys.argv[1]
    except:
        script_file = '.\\RadarMode_IC2_API.txt'

        print()
        print('WARNING: You did not specify any script file - using default file: default_udp_script.txt')
        print()

    with open(script_file) as myfile:
        container = myfile.read()

    myfile.close()

    newthread = ClientThread('192.168.1.104', 12345)
    newthread.start()

    p = Process(target=display, args=('bob', q))
    p.start()

    runUDPcommands(container, UDP_IP_ADDRESS, UDP_PORT_NOs)

    try:
        data = q.get()
        win = sps.blackmanharris(newthread.samples + 1)[:-1]

        data_win = data * win[:, None, None]
        data_f = np.fft.fft(data_win, axis=0)/(32768*newthread.samples)

        plt.plot(20*np.log10(np.abs(data_f[:, :, 0][0:512])))
        plt.legend(['RX1', 'RX2', 'RX3', 'RX4'])
        plt.grid()
    except:
        print('No data available in queue')

    print('Wait until Thread is terminating')
    newthread.join()

    newthread.mytcp.s.close()
