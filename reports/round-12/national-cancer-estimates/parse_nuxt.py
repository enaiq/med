"""Read simple Nuxt object literals as data; never execute their script."""
import json, re, sys
from dataclasses import dataclass
from pathlib import Path
from lxml import html
@dataclass
class Name:
 value:str
class Read:
 def __init__(self,text):
  self.text=text;self.p=0
 def take(self,s):
  self.sp()
  if not self.text.startswith(s,self.p):raise ValueError((s,self.p,self.text[self.p:self.p+80]))
  self.p+=len(s)
 def sp(self):
  while self.p<len(self.text) and self.text[self.p].isspace():self.p+=1
 def peek(self):
  self.sp();return self.text[self.p:self.p+1]
 def name(self):
  k=re.match(r'[A-Za-z_$][A-Za-z_$0-9]*',self.text[self.p:])
  if not k:raise ValueError((self.p,self.text[self.p:self.p+70]))
  self.p+=len(k[0]);return k[0]
 def value(self):
  c=self.peek()
  if c=='{':
   self.take('{'); o={}
   while self.peek()!='}':
    k=self.value() if self.peek()=='"' else self.name()
    self.take(':'); o[k]=self.value()
    if self.peek()!=',':break
    self.take(',')
   self.take('}');return o
  if c=='[':
   self.take('[');a=self.args(']');return a
  if c=='"':
   v,n=json.JSONDecoder(strict=False).raw_decode(self.text,self.p);self.p=n;return v
  if c=='-' or c.isdigit():
   n=re.match(r'-?[0-9]+(?:\.[0-9]+)?(?:[Ee][+-]?[0-9]+)?',self.text[self.p:])[0]
   self.p+=len(n);return float(n) if any(k in n for k in '.eE') else int(n)
  if c=='!':
   self.take('!');return not self.value()
  k=self.name()
  if k=='void':self.value();return None
  return {'null':None,'undefined':None,'true':True,'false':False}.get(k,Name(k))
 def args(self,end):
  a=[]
  while self.peek()!=end:
   a.append(self.value())
   if self.peek()!=',':break
   self.take(',')
  self.take(end);return a
def hydrate(source):
 t=html.fromstring(Path(source).read_bytes())
 snippet=next(s.text for s in t.xpath('//script') if (s.text or '').startswith('window.__NUXT__='))
 h=re.match(r'window\.__NUXT__=\(function\(([^()]*)\)\{return\s+',snippet)
 assert h
 variables=h[1].split(',');r=Read(snippet[h.end():]);data=r.value();r.take('}');r.take('(')
 args=r.args(')');r.take(');');assert not r.peek()
 m=dict(zip(variables,args))
 def resolve(d):
  if isinstance(d,Name):return m[d.value]
  if isinstance(d,list):return [resolve(x) for x in d]
  if isinstance(d,dict):return {k:resolve(v) for k,v in d.items()}
  return d
 return resolve(data)['data'][0]
if __name__=='__main__':json.dump(hydrate(sys.argv[1]),sys.stdout,ensure_ascii=False)
