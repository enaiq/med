#!/usr/bin/env python3
"""Fetch small public NCBI BigWig intervals with standard HTTP Range and BBI index traversal.
No sequence reads, individual data, alterations, or authentication required.
"""
import struct,urllib.request,re,zlib,functools,json,concurrent.futures,sys,pathlib,collections
U=urllib.request
class Reader:
 def __init__(self,u,local=False):
  self.u=u; self.local=local; self.log=[]
  self.bytes=0
  z=self.chunk(0,64)
  a=struct.unpack('<IHHQQQHHQQIQ',z)
  if a[0]!=0x888FFC26:raise ValueError('Bad or unsupported bigWig header')
  self.ct,self.ix,self.z=a[3],a[5],a[10]
 @functools.lru_cache(maxsize=4096)
 def chunk(self,n,l):
  if self.local:
   with open(self.u,'rb') as f:f.seek(n);return f.read(l)
  r=U.Request(self.u,headers={'Range':f'bytes={n}-{n+l-1}','User-Agent':'Med public evidence verification','Accept-Encoding':'identity'})
  with U.urlopen(r,timeout=21) as v:
   if v.status!=206 or not v.headers.get('Content-Range','').startswith(f'bytes {n}-'):
    raise ValueError(f'Expected public byte range, got HTTP {v.status}')
   b=v.read(l+1)
  if len(b)!=l:raise ValueError(f'Unexpected length {n} {l} {len(b)}')
  self.bytes+=len(b);self.log.append([n,l]);return b
 def chrom(self,key):
  h=struct.unpack('<IIIIQQ',self.chunk(self.ct,32));assert h[0]==0x78CA8C91
  k,v=h[2:4];assert v==8
  def walk(o):
   typ,r,n=struct.unpack('<BBH',self.chunk(o,4));a=self.chunk(o+4,n*(k+8)); rows=[(a[i*(k+8):i*(k+8)+k].split(b'\0',1)[0].decode(),a[i*(k+8)+k:(i+1)*(k+8)]) for i in range(n)]
   if typ:
    for nm,b in rows:
     if nm==key:return struct.unpack('<II',b)
   else:
    for i,(nm,b) in enumerate(rows):
     if nm<=key and (i+1==len(rows) or key<rows[i+1][0]):return walk(struct.unpack('<Q',b)[0])
   raise ValueError('Chromosome not found '+key)
  return walk(self.ct+32)
 def blocks(self,c,start,end):
  h=struct.unpack('<IIQIIIIQII',self.chunk(self.ix,48));assert h[0]==0x2468ACE0
  def walk(o):
   typ,r,n=struct.unpack('<BBH',self.chunk(o,4));fmt='<IIIIQQ' if typ else '<IIIIQ'; d=struct.calcsize(fmt); bb=self.chunk(o+4,n*d)
   for k in struct.iter_unpack(fmt,bb):
    a,b,f,g=k[:4]
    if (a,b)>=(c,end) or (f,g)<=(c,start):continue
    if typ:yield tuple(k[4:6])
    else:yield from walk(k[4])
  return sorted(set(walk(self.ix+48)))
 def intervals(self,chrom,st,en):
  c,chrom_size=self.chrom(chrom);assert en<=chrom_size
  r=[]
  for offset,size in self.blocks(c,st,en):
   bb=self.chunk(offset,size);bb=zlib.decompress(bb) if self.z else bb;p=0
   while p<len(bb):
    ch,a,b,step,span,t,_,n=struct.unpack_from('<IIIIIBBH',bb,p);p+=24
    if t==1:
     for j in range(n):
      x,y,f=struct.unpack_from('<IIf',bb,p);p+=12
      if ch==c and y>st and x<en:r.append([max(x,st),min(y,en),float(f)])
    elif t==2:
     for j in range(n):
      x,f=struct.unpack_from('<If',bb,p);p+=8
      if ch==c and x+span>st and x<en:r.append([max(x,st),min(x+span,en),float(f)])
    elif t==3:
     for j in range(n):
      f,=struct.unpack_from('<f',bb,p);p+=4;x=a+j*step
      if ch==c and x+span>st and x<en:r.append([max(x,st),min(x+span,en),float(f)])
    else:raise ValueError('Unknown bigWig section type')
  return {'chrom':chrom,'chrom_size':chrom_size,'fetch_start_0_based':st,'fetch_end_open':en,'byte_count':self.bytes,'public_byte_ranges':self.log,'coverage_intervals':sorted(r)}
