#!/usr/bin/env python3

import os
import argparse
import random
import numpy as np

ref = '/home/blackbeard/Desktop/ref/hg19.fa'
scale = '/home/blackbeard/Desktop/gad/results.txt'

def argument():
    parser=argparse.ArgumentParser(description='Input data for reads and ROI',
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--length', type=str, help='Length of reads')
    parser.add_argument('--chr', type=str, help='Number of chromosome')
    parser.add_argument('--left', type=str, help='Left coordinate')
    parser.add_argument('--right', type=str, help='Right coordinate')
    parser.add_argument('--cover', type=str, help='Covarage of data')
    parser.add_argument('--output', type=str, help='Output fastq-file')
    args = parser.parse_args()
    return args

def lit(a):
    if a == 'a':
        b = 'A'
    if a == 't':
        b = 'T'
    if a == 'c':
        b = 'C'
    if a == 'g':
        b = 'G'
    if a == 'A' or a == 'T' or a == 'C' or a == 'G':
        b = a
    return b

def line(a):
    b = ''
    for i in range(len(a)):
        b = b + lit(a[i])
    return b

args=argument()
l = int(args.length)
c = args.chr
left = int(args.left)
right = int(args.right)
cover = int(args.cover)
out = args.output
qual = ''
for i in range(l):
    qual = qual + "="

print(l, ' ', c, ' ', left, ' ', right, ' ', cover)
print(random.randint(1,100))
f = open(ref, 'r')
k = False
count = 0
string = ''
for s in f:
    if k == True:
        if count >= left and count <= right and count >= left and count+50 <= right:
            string = string + line(s[:len(s)-1])
        if count >= left and count <= right and count+50 >= left and count+50 > right:
            i = 0
            while count+i<=right:
                string = string + lit(s[i])
                i += 1
            break
        if count < left and count <=right and count+50 >= left and count+50 <=right:
            i=0
            for i in range(50):
                if count+i >= left:
                    string = string + lit(s[i])
        count += 50
    if s[0] == '>' and s[1] == 'c' and s[2] == 'h' and s[3] == 'r':
        if s[4:len(s)-1] == c:
            k = True
        else:
            k = False
    else:
        continue
f.close()
num_read = 1
string2 = ''
mutation = 'AGCTAGCTAGC'
mutation1 = 'AGCT'
for i in range(len(string)):
    num = random.randint(1,1000)
    if num > 1:
        string2 = string2 +string[i]
    if num == 1:
        nim = random.randint(1,7)
        if nim == 1:
            i += 1
        if nim > 1 and nim < 5:
            j = 0
            while string[i] != mutation[j]:
                j+=1
            string2 = string2 + mutation[j+nim-1]
        if nim > 4:
            j = 0
            while string[i] != mutation[j]:
                j+=1
            string2 = string2 + mutation[j+nim-1]
            i = i - 1
f = open(out, 'w')
scale_f = open(scale, 'r')
fines = scale_f.readlines()
scale_f.close()
length_fines = len(fines)
quality = np.zeros(length_fines)
distance = np.zeros(length_fines+1)
for i in range(length_fines):
    quality[i] = float(fines[i].split('\t')[0])
    distance[i] = float(fines[i].split('\t')[1])
for i in range(cover):
    since = random.randint(1,100)
    start = since
    between = 100
    read = ''
    for j in range(len(string)):
        if j > start and j <= start+l:
            read = read + string2[j]
        if j > start+l:
            start = start + l + 100
            if start+l > len(string2):
                break
            f.write('@artificial'+str(num_read)+'\n')
            num_read += 1
            read2 = ''
            qual = ''
            for k in range(len(read)):
                u = random.uniform(0,1000)
                for k1 in range(length_fines):
                    if u <= distance[k1] and u >= distance[k1+1]:
                        qual = qual + chr(int(quality[k1]))
                        r = random.uniform(0,1)
                        if r > pow(10,quality[k1]/10)/(1+pow(10,quality[k1]/10)):
                            read2 = read2 + mutation1[random.randint(0,3)]
                        else:
                            read2 = read2 + read[k]
            f.write(read2+'\n')
            read = ''
            f.write('+\n')
            f.write(qual+'\n')
f.close()
