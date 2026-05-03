import time
import random
import socket

my_bytes = bytearray(4096000)
start_time = time.time()
for x in range(4096000):
    y=random.randrange(256)
    my_bytes.append(y)
end_time = time.time()
print('rcvtime=',end_time-start_time)


server_address = ('192.168.0.93', 12345)
print ('connecting to %s port %s' % server_address)
sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
sock.connect(server_address)
while True:
    # Create a TCP/IP socket
    sock.send(my_bytes)
#    sock.close()
#    time.sleep(0.05)
