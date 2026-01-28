#!/usr/bin/env python3

import os
import sys
import argparse
import random
import numpy as np
from datetime import datetime
from pathlib import Path

script_directory = Path(__file__).resolve().parent
print(script_directory)
print(type(script_directory))
scale = str(script_directory)+'/results.txt'
length = str(script_directory)+'/length.txt'
mutation = 'AGCTAGCTAGC'
mutation1 = 'AGCT'

def argument():
    parser=argparse.ArgumentParser(description='Input data for reads and ROI',
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--ref', type=str, help='Reference genome')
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

def region(left,right,c): #Extraction of sequence from reference genome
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
    return string

def sv_del(string):
    new = ''
    nim = random.randint(left+3*(right-left)/10,right-3*(right-left)/10)
    for i in range(len(string)):
        if i < nim or i > nim + 2000000:
            new = new + string[i]
    return new

def mut(string): #Generation of mutations in sequence
    string2 = ''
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
    return string2

args=argument()
c = args.chr
ref = args.ref
left = int(args.left)
right = int(args.right)
cover = int(args.cover)
out = args.output

string1 = region(left,right,c)
string2 = sv_del(string1)
string3 = mut(string2)

scale_f = open(scale, 'r')
fines = scale_f.readlines()
scale_f.close()
length_fines = len(fines)
quality = np.zeros(length_fines)
distance = np.zeros(length_fines+1)
for i in range(length_fines):
    quality[i] = float(fines[i].split('\t')[0])
    distance[i] = float(fines[i].split('\t')[1])
length_f = open(length, 'r')
lines = length_f.readlines()
length_lines = len(lines)
quality_l = np.zeros(length_lines)
distance_l = np.zeros(length_lines+1)
for i in range(length_lines):
    quality_l[i] = float(lines[i].split('\t')[0])
    distance_l[i] = float(lines[i].split('\t')[1])

f = open(out, 'w')
num_read = 1
qual = ''
for i in range(cover):
    print(i+1, '  ', datetime.now())
    since = random.randint(1,100)
    start = since
    between = 100
    read = ''
    rand_l = random.uniform(0,1000)
    for j in range(length_lines):
        if rand_l <= distance_l[j] and rand_l >= distance_l[j+1]:
            l = quality_l[j]
            break
    for j in range(len(string3)):
        if j > start and j <= start+l:
            read = read + string3[j]
        if j > start+l:
            rand_l = random.uniform(0,1000)
            for k in range(length_lines):
                if rand_l <= distance_l[k] and rand_l >= distance_l[k+1]:
                    l = quality_l[k]
                    break
            start = start + l + 100
            if start+l > len(string3):
                break
            if len(read) < 100:
                continue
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
