# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 16:24:37 2019

@author: Steradian
"""

from Crypto.PublicKey import RSA
from Crypto.Cipher import PKCS1_OAEP
from Crypto.Signature import PKCS1_v1_5
from Crypto.Hash import SHA512, SHA384, SHA256, SHA, MD5
from Crypto import Random
from base64 import b64encode, b64decode
import netifaces as nif

import os
import getopt
import sys

hash = "SHA-256"

version = '1.0'
verbose = False

#print('ARGV      :', sys.argv[1:]);

macId = ''
code = ''
options, remainder = getopt.getopt(sys.argv[1:], 'hvm:c:', ['help',
                                                         'version=',
                                                         'bindmac=',
                                                         'code='
                                                         ])

#print('OPTIONS   :', options)

for opt, arg in options:
    #if opt in ('-o', '--output'):
    #    output_filename = arg
    if opt in ('-v', '--version'):
        print('ui_licenseGen.exe version {}'.format(version))
        sys.exit()
    elif opt in ('-h', '--help'):
        print('UI license generation script')
        print('Version {}'.format(version))
        print('Usage:')
        print('     -m, --bindmac: MAC ID used for license generation')
        print('     -c, --code   : Code used to store the license information locally')        
        print('     -v, --version: Prints the version number')
        print('     -h, --help   : Prints this message and exit')
        print('')
        print('     Example: ui_licenseGen.exe -m 98-28-A6-2C-A7-A8 -c Sumeer_Acer')
        print('')
        sys.exit()
    elif opt in ('-m', '--bindmac'):
        macId = arg
    elif opt in ('-c', '--code'):
        code = arg

#print('VERSION   :', version)
#print('VERBOSE   :', verbose)
print('    MACID     :', macId)
print('    CODE      :', code)
#print('REMAINING :', remainder)

if (macId == ''):
    print('No MAC ID given')
    sys.exit()
    
if (code == ''):
    print('    No code is given ... using temp')
    code = 'temp'
    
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

licenseGen = 1
licenseValidate = 0

privKey = RSA.importKey(open('D:\\Users\\Sumeer\\python\\rsakey.pem').read())

macId = macId.replace(':','').lower()
macId = macId.replace('-','')
print('    MAC ID used for license generation is', macId)

text = macId.encode('utf-8')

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
    print('')
    print('    signature =', license_signature);
    
    path = "LicenseInfo\\UI\\licenses\\" + code
    try:
        os.makedirs(path)
    except FileExistsError:
        # directory already exists
        pass

    with open(path + '\\sts_license.lic', 'w') as file:
        file.write(license_signature)
        print('')
        print('    License written to {}'.format(path + '\\sts_licenses.lic'))
    
    with open(path + '\\sts_license.txt', 'w') as file:
        file.write('*IFMAC:' + macId + '*CODE:' + code)
        
        