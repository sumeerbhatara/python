# -*- coding: utf-8 -*-
"""
Created on Fri May  6 10:52:10 2022

@author: steradian
"""

chirpperlp = 7
bytespersamp = 2

for i in range (0, 200):
    if (((64*i - 8) % (bytespersamp * chirpperlp)) == 0):
        k1 = (64*i - 8) // (bytespersamp * chirpperlp)
        break
    else:
        i = i +1
for j in range (0, 100):
    if (((64*j + 8) % (bytespersamp * chirpperlp)) == 0):
        k2 = ((64*j + 8) // (bytespersamp * chirpperlp))
        print(k2)
        #break
    else:
        j = j +1


print("num extra samples that can be added = ", k1, "num extra samples that can be subtracted = ", k2 )