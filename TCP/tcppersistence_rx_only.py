# -*- coding: utf-8 -*-
"""
Created on Sun Jul 19 15:56:16 2020

@author: rakes
"""

#https://pymotw.com/2/socket/tcp.html#:~:text=socket%20%E2%80%93%20Network%20Communication%20%C2%BB-,TCP%2FIP%20Client%20and%20Server,%2C%20communication%20is%20bi%2Ddirectional.
import socket
import sys
import time

# total arguments 
n = len(sys.argv) 
for i in range(1, n): 
    print(sys.argv[i], end = " ")


# Create a TCP/IP socket
sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
# Bind the socket to the port
server_address = ('192.168.0.93', 12345)
print('starting up on %s port %s' % server_address)
sock.bind(server_address)
# Listen for incoming connections
sock.listen(1)
pktcnt=0
loopcnt=0
while True:
    # Wait for a connection
#    print('waiting..', end = '')
    connection, client_address = sock.accept()
    try:
#        print('got packet from', client_address, end = '')
        pktcnt+=1
        print('packet No',pktcnt, end = ', ')
        start_time = time.time()

        # Receive the data in small chunks and retransmit it
        datalength=0
        if loopcnt>1000:    
            break
        
        while True:
            data = connection.recv(40960)
            
            if data:
                datalength+=len(data)
#                loopcnt=loopcnt+1
#                print('pktlength=',loopcnt,', ',datalength, end=', ')
                
            if datalength>=4096000:
                end_time = time.time()
                print('pktlength=',datalength, end = ', ')
                print('rcvtime=',end_time-start_time,loopcnt)
                datalength=0
                loopcnt=loopcnt+1
                start_time = time.time()
            if loopcnt>=1000:    
                break
            
    finally:
        # Clean up the connection
        connection.close()    
