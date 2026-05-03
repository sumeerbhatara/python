# -*- coding: utf-8 -*-
"""
Created on Wed Nov  6 08:58:26 2019

@author: Steradian
"""

#from Crypto.PublicKey import RSA  
#from Crypto.Hash import SHA256
#from Crypto.Signature import PKCS1_PSS
#import base64

#Export RSA public/private KEY in PEM format  
#key = RSA.generate(2048)  
#privKey = key.exportKey('PEM').decode('ascii')
#pubKey =  key.publickey().exportKey('PEM').decode('ascii')
#
##save PEM key into the file  
#with open('D:\\Users\\Sumeer\\python\\rsakey.pem', 'w') as file:  
#    file.write(str(privKey))
#  
#with open('D:\\Users\\Sumeer\\python\\rsapub.pem', 'w') as file:  
#    file.write(str(pubKey))

#privKey = RSA.importKey(open('D:\\Users\\Sumeer\\python\\rsakey.pem').read())
#pubKey = RSA.importKey(open('D:\\Users\\Sumeer\\python\\rsapub.pem').read())
#
#text = "abcdefgh".encode('utf-8')
#h = SHA256.new()
#h.update(text)
#signer = PKCS1_PSS.new(privKey)
#signature = signer.sign(h)
##signature = key.sign(hash, '')
##print('signature=', signature)
#
#license_signature = base64.b64encode(signature).decode('ascii')
#
#print('{}'.format(license_signature))
#
#with open('D:\\Users\\Sumeer\\python\\license.key', 'w') as file:
#    file.write(license_signature)
#
#
##At the receiver side, verification can be done like using the public part of the RSA key:  
##RSA Signature Verification
#
#signature1 = base64.b64decode(license_signature)
#
#h = SHA256.new()  
#h.update(text)  
#verifier = PKCS1_PSS.new(pubKey)  
#if verifier.verify(h, signature1):  
#    print("The signature is authentic.")  
#else:  
#    print("The signature is not authentic.")

from Crypto.PublicKey import RSA
from Crypto.Cipher import PKCS1_OAEP
from Crypto.Signature import PKCS1_v1_5
from Crypto.Hash import SHA512, SHA384, SHA256, SHA, MD5
from Crypto import Random
from base64 import b64encode, b64decode
import netifaces as nif

hash = "SHA-256"

def newkeys(keysize):
    random_generator = Random.new().read
    key = RSA.generate(keysize, random_generator)
    private, public = key, key.publickey()
    return public, private

def importKey(externKey):
    return RSA.importKey(externKey)

def getpublickey(priv_key):
    return priv_key.publickey()

def encrypt(message, pub_key):
    #RSA encryption protocol according to PKCS#1 OAEP
    cipher = PKCS1_OAEP.new(pub_key)
    return cipher.encrypt(message)

def decrypt(ciphertext, priv_key):
    #RSA encryption protocol according to PKCS#1 OAEP
    cipher = PKCS1_OAEP.new(priv_key)
    return cipher.decrypt(ciphertext)

def sign(message, priv_key, hashAlg="SHA-256"):
    global hash
    hash = hashAlg
    signer = PKCS1_v1_5.new(priv_key)
    if (hash == "SHA-512"):
        digest = SHA512.new()
    elif (hash == "SHA-384"):
        digest = SHA384.new()
    elif (hash == "SHA-256"):
        digest = SHA256.new()
    elif (hash == "SHA-1"):
        digest = SHA.new()
    else:
        digest = MD5.new()
    digest.update(message)
    return signer.sign(digest)

def verify(message, signature, pub_key):
    signer = PKCS1_v1_5.new(pub_key)
    if (hash == "SHA-512"):
        digest = SHA512.new()
    elif (hash == "SHA-384"):
        digest = SHA384.new()
    elif (hash == "SHA-256"):
        digest = SHA256.new()
    elif (hash == "SHA-1"):
        digest = SHA.new()
    else:
        digest = MD5.new()
    digest.update(message)
    return signer.verify(digest, signature)

#pubKey, key = newkeys(2048)
#privKey = key.exportKey('PEM').decode('ascii')
#pubKey =  key.publickey().exportKey('PEM').decode('ascii')
#
##save PEM key into the file  
#with open('D:\\Users\\Sumeer\\python\\rsakey.pem', 'w') as file:  
#    file.write(str(privKey))
#  
#with open('D:\\Users\\Sumeer\\python\\rsapub.pem', 'w') as file:  
#    file.write(str(pubKey))

licenseGen = 1
licenseValidate = 0

privKey = RSA.importKey(open('D:\\Users\\Sumeer\\python\\rsakey.pem').read())
#pubKey = RSA.importKey(open('D:\\Users\\Sumeer\\python\\rsapub.pem').read())

#text = '185680a6bd37'.encode('utf-8')
text = 'd0c5d33c7e25'.encode('utf-8')

if (licenseGen == 1):
    priv = """MIIEpAIBAAKCAQEA0SSR8qzCjuTnfRA1Mf1hBfj5It/6SyYnCjj4HQ2j0iLZxo1Q 
              3oh6wMKn4y9fz4ATUlOM70PmUZpOjo7BfEvzi89BZ7JZIrYrsA9UesENJ1d7jvdo
              8JPSFOXfVGoHWSEyvHghWVX02uNwM9zmAC3YoyqEVMjsYiU1Hw6rYEh4fyYysAm1
              WsIOYmu2SPN84XhsABXQJbbd4dGJsjxv7jQ3Y72IQkbyVSCH4UtGilE9x2YdaaBr
              egxlFuU1MshKgyy7yj0HZ6wjVPioUTPC9A6pLswy9TwTKmo9JjLoIn14HwP9hNvw
              WNMsegXegB+Ue7V/A/BDXfO5rIXZfP9d7UmNbQIDAQABAoIBABuzJEFn8DzMxHwj
              8We1j2wjFZww3g2l9/W6peHzNIdYZk+N1/AhU2DEZ0gHtkDdTbHRrxDhhVe5gD4R
              Wj8EMDWMNbVuQa//QLoIzb+UYhGb3JmK2zNB4MkzyOh9QovjgbzEjGYwpEV5ahr0
              XuIXMGIr92rjUauOEgMTBk+ySYNNZleIWZjQQ+q+L5mn/e/exxEMNf1btFIim/QU
              JzImO/csyNnpSyBPyiAXmfkGAk8FhBHmUZc1G4yv6yNztKQPaxyd4CqX+7eFAgx6
              Ka/Pnu9tW2oUUXzDArT0WnKD9bPrU1IP91m1kAF4eHcPJEZpzGi2twzP+99c8lhc
              KoEeQwECgYEA1NydLfUoFoKlni2N8/ofVOTQIxqS4Syo8FGAi7zVYcDUXme+CWUJ
              Za+HJDDJ5Yo6rXtEe692Hnq5YxtOUNCCDE8JrgCQGT55naLlAJOzim35JILXwBzx
              SNxTtRb5NCSG+nBCSSSpopIpOpzk0geiwdZrYoc5SQi96AVixspcqrUCgYEA+4cE
              NUD5n05ermiQBE6NgFfQNDGMsnLjwniPrFLzTKEASQlsrxWFAw2dnUIrsypMnT/s
              8JJ4dylmVxCrDJSVAMNe26FiKjDmkz/C5fIhlitYSAiyUSIaWylW10u9l/p1P48x
              y7nMSjqqF0dIHC878jD3UYQtFsOcAdOsjNW/stkCgYEAhR1RziO55hndqIWkeCa6
              4UQWRV2g7OAY5fCSCtEUQAVuyXrnBMkCj2ytfpxkJf/DoimsMg0QOQ9WT/wLhc5f
              BYOH8iC3/JFtTH9J5op3hOIxI/wPIDz5Ry9BycWMImeVYZhCW6tpyhjNX7IuBopv
              5fhJP1yBHoMw/6AenWJ/gOECgYB4+dJzTqIBFi+B0Tbba3Cxdwrj36UdOxcCtPvd
              VTRB+fnqJwdIGqCT/Ft/hJECJmkdBN8QQlKAdcAMRi8O6PPVnyIjnrZZNpXf4r35
              3QB8erKGSvCBB1cH25UyDfLNgyAbhuLbaqywUxD2C0nKjIlXjmeVpG4PUdvaIRYP
              0srV2QKBgQCSELotsoDESdSiGsQ/yaolZpMbkAolC9dS6nyZsqWjsrgVtmcX2QmJ
              jrQKPJdLI4NmID+U3LcTDc3zF1kSH5rnesV1WZGudQSGk0H9ttl2e45P5Q1dGak5
              JxaHtPgUua50Ga1ds5AEErsnbp8FwGfEzh1q9YbNfQk8Z6cR4j3RCQ=="""
    signature = sign(text, privKey)

    license_signature = b64encode(signature).decode('ascii')
    print('signature = ', license_signature);
    
    with open('D:\\Users\\Sumeer\\python\\license.lic', 'w') as file:
        file.write(license_signature)

if (licenseValidate == 1):
    
    pub = """MIIBIjANBgkqhkiG9w0BAQEFAAOCAQ8AMIIBCgKCAQEA0SSR8qzCjuTnfRA1Mf1h
             Bfj5It/6SyYnCjj4HQ2j0iLZxo1Q3oh6wMKn4y9fz4ATUlOM70PmUZpOjo7BfEvz
             i89BZ7JZIrYrsA9UesENJ1d7jvdo8JPSFOXfVGoHWSEyvHghWVX02uNwM9zmAC3Y
             oyqEVMjsYiU1Hw6rYEh4fyYysAm1WsIOYmu2SPN84XhsABXQJbbd4dGJsjxv7jQ3
             Y72IQkbyVSCH4UtGilE9x2YdaaBregxlFuU1MshKgyy7yj0HZ6wjVPioUTPC9A6p
             Lswy9TwTKmo9JjLoIn14HwP9hNvwWNMsegXegB+Ue7V/A/BDXfO5rIXZfP9d7UmN
             bQIDAQAB"""

    keyDER = b64decode(pub)
    pubKey = RSA.importKey(keyDER);

    with open('D:\\Users\\Sumeer\\python\\license.lic', 'r') as file:
        license_signature = file.read()
    
    signature = b64decode(license_signature)
    
    for i in nif.interfaces():
        addrs = nif.ifaddresses(i)
        try:
            validity = False
            if_mac = addrs[nif.AF_LINK][0]['addr']
            if_ip = addrs[nif.AF_INET][0]['addr']
        
            macId = if_mac.replace(':', '').lower();
        
            if (macId == ''):
                continue;

            print('Trying MAC ID {} and IP {}'.format(if_mac, if_ip));
            
            #At the receiver side, verification can be done like using the public part of the RSA key:  
            #RSA Signature Verification  
            validity = verify(macId.encode('utf-8'), signature, pubKey)
            if (validity == True):
                print('License is validated with MAC ID {}'.format(if_mac));
            break;     
        except:
            #IndexError, KeyError: #ignore ifaces that dont have MAC or IP
            if_mac = if_ip = None
            #if if_ip == ip:
            #    return if_mac

    if (validity == False):
        print('License is invalid')
    else:
        print('License is valid');

