#!/usr/bin/env python3

# This script will take in an s:=#X-#x, t:=#Y-#y, and v:=signed inversion number target, l:=word length
# and return the number of words (or memory used) in xyXY that meet these parameters.
#
# This was the BFS from hell.
#
# Also, it can count the number of words in a pruned search.
# - DT, 11/04/2024

import sys
import argparse
from math import ceil
import os
import subprocess

parser = argparse.ArgumentParser(
                    prog='solkit/segtool',
                    description='computes number of words in xyXY given certain parameters.',
                    epilog='')

parser.add_argument( "-l", "--length", help="pass the length of word word you want to analyze. If only doing a partial word, pass -p inv or -p pruned depending on whether you want segregated word statistics with respect to the inversion number or D_4 x D_n pruning.", default = 0, type = int, dest = "l" )
parser.add_argument( "-o", "--output", help="specify an output filename relative to cwd", default=None, dest="o", type = str )
parser.add_argument( "--pfix", help="specify a prefix count for segregated buckets.", default = 1, type = int, dest = "pfix" )

args = vars( parser.parse_args() )

wordlen = args['l']
outfile = os.path.join(os.getcwd(),args["o"])

syms = [
    {'X':'X', 'Y':'Y', 'x':'x', 'y':'y'},
    {'X': 'x', 'Y': 'y', 'x': 'X', 'y': 'Y'},
    {'X': 'Y', 'Y': 'X', 'x': 'y', 'y':'x'},
    {'X': 'y', 'Y': 'x', 'x':'Y', 'y':'X'},
    {'X':'x', 'Y':'Y', 'x':'X', 'y':'y'},
    {'X':'X', 'Y':'y', 'x':'x', 'y': 'Y'},
    {'X': 'Y', 'Y':'x', 'x': 'y', 'y':'X'},
    {'X':'y', 'Y':'x', 'x':'Y', 'y':'X'}
]

def genwords(w,targlen):
    if len(w) == targlen:
        yield w
    else:
        for let in "XYxy".replace(w[-1].swapcase(),""):
            yield from genwords(w+let,targlen)

def heislabel(w):
    l = [0,0,inv(w)]
    for let in w:
        if let == "X":
            l[0]+=1
        elif let == "x":
            l[0]-=1
        elif let == "Y":
            l[1]+=1
        else:
            l[1]-=1
    return tuple(l)

def minabcd(l,s,t):
    if s > 0 or t < 0:
        raise Exception('s and/or t out of range')
    if l+3*s+t < 0: return s*(l+s+t) >> 1  # y^b X^c Y^d
    if l-s-3*t < 0: return -t*(l-s-t) >> 1  # x^a y^b X^c
    return -((l-s+t)**2 >> 4)   # parabola min in interval a,d >= 0

# min and max inversion number for all valid (l,s,t)
def minmaxinv(l,s,t):
    if abs(s)+abs(t) > l or (l+s+t)%2:
        raise Exception('s and/or t out of range')
    if s <= 0:
        if t >= 0: m = minabcd(l,s,t)   # x^a y^b X^c Y^d
        else: m = s*t+minabcd(l,t,-s)   # y^b X^c Y^d x^a
    else:
        if t <= 0: m = minabcd(l,-s,-t) # X^c Y^d x^a y^b
        else: m = s*t+minabcd(l,-t,s)   # Y^d x^a y^b X^c
    return (m,s*t-m)                    # max reverse of min

# Signed inversion number for alphabetic words
def inv(word):
    t = 0
    for j in range(len(word)-1):
        a = word[j]
        for k in range(j+1,len(word)):
            b = word[k]
            if a.lower() > b.lower():
                t += (-1)**a.isupper()*(-1)**b.isupper()
    return t

class Node:
    def __init__(self,label=(0,1,0),children=[],lastlet="Y",length=1,sw="Y"): # For label 1 = X -1 = x , 1 = Y -1 = y , and so on.
        self.label=label
        self.children=children
        self.lastlet=lastlet
        self.length=length
        self.startword=sw
    def get_children(self):
        if not self.children:
            sl,tl,vl=self.label
            for nextletter in [let for let in 'xyXY'.replace(self.lastlet.swapcase(),'')]:
                newsl=sl
                newtl=tl
                newvl=vl
                if nextletter in 'xX':
                    newvl+=tl*(nextletter=='X' and 1 or -1)
                    newsl+=(nextletter=='X' and 1 or -1)
                else:
                    newtl+=(nextletter=='Y' and 1 or -1)
                k = (newsl,newtl,newvl)
                self.children.append(Node(k,[],nextletter,self.length+1,self.startword))
    def __str__(self):
        return str(self.label)
    def list_children(self):
        if not self.children:
            self.get_children()
        return " ".join([str(c) for c in self.children])

#def search_inv(node,targlen):
#    counts={}
#    node.get_children()
#    counts[(*node.label,node.lastlet,node.startword)]=1
#    curlen=node.length
#    while curlen < targlen:
#        count_copy={} # the next row
#        curlen+=1
#        for lab in counts:
#            s,t,v,lastlet,sw=lab
#            node = Node((s,t,v),[],lastlet,curlen,sw)
#            node.get_children()
#            for c in node.children:
#                sc,tc,vc=c.label
#                if ( *c.label,c.lastlet,c.startword ) not in counts:
#                    if ( *c.label,c.lastlet,c.startword ) in count_copy:
#                        count_copy[( *c.label,c.lastlet,c.startword )] += counts[lab]
#                    else:
#                        count_copy[( *c.label,c.lastlet,c.startword )] = counts[lab]
#                else:
#                    count_copy[( *c.label,c.lastlet,c.startword )] = counts[lab] + counts[( *c.label,c.lastlet,c.startword )]
#        counts=count_copy
#    compressed_counts = {}
#    for it in counts:
#        s,t,v,_,sw=it
#        if ( s,t,v,sw ) in compressed_counts:
#            compressed_counts[(s,t,v,sw)] += counts[it]
#        else:
#            compressed_counts[(s,t,v,sw)] = counts[it]
#    return dict(sorted(compressed_counts.items(), key=lambda x:x[1], reverse=True))

def search_inv(node,targlen):
    counts={}
    node.get_children()
    counts[(*node.label,node.lastlet)]=1
    curlen=node.length
    while curlen < targlen:
        count_copy={} # the next row
        curlen+=1
        for lab in counts:
            s,t,v,lastlet=lab
            node = Node((s,t,v),[],lastlet,curlen)
            node.get_children()
            for c in node.children:
                sc,tc,vc=c.label
                if ( *c.label,c.lastlet ) not in counts:
                    if ( *c.label,c.lastlet ) in count_copy:
                        count_copy[( *c.label,c.lastlet )] += counts[lab]
                    else:
                        count_copy[( *c.label,c.lastlet )] = counts[lab]
                else:
                    count_copy[( *c.label,c.lastlet )] = counts[lab] + counts[( *c.label,c.lastlet )]
        counts=count_copy
    compressed_counts = {}
    for it in counts:
        s,t,v,_=it
        if ( s,t,v ) in compressed_counts:
            compressed_counts[(s,t,v)] += counts[it]
        else:
            compressed_counts[(s,t,v)] = counts[it]
    return dict(sorted(compressed_counts.items(), key=lambda x:x[1], reverse=True))

def merge_counts(clist):
    retdict = clist[0].copy()
    for c2 in clist[1:]:
        for label, count in c2.items():
            if label in retdict.keys():
                retdict[label] += int(count)
            else:
                retdict[label] = int(count)
    
    #return retdict#dict(sorted(retdict.items(), key=lambda x:x[1], reverse=True))
    return dict(sorted(retdict.items(), key=lambda x:x[1], reverse=True))


counts_Y = search_inv(Node(heislabel("Y"),[],"Y",1,"Y"), wordlen)
counts_y = search_inv(Node(heislabel("y"),[],"y",1,"y"), wordlen)

if outfile:
    with open( outfile, 'a' ) as f:
        for lab in counts_Y:
            f.write(f"{lab[0]},{lab[1]},{lab[2]},{counts_Y[lab]},{ceil(int(counts_Y[lab])*8/1000000)},Y\n")
        for lab in counts_y:
            f.write(f"{lab[0]},{lab[1]},{lab[2]},{counts_y[lab]},{ceil(int(counts_y[lab])*8/1000000)},y\n")
