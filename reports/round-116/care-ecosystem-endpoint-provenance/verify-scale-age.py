from math import sqrt
n1,n2=512,268
N=n1+n2
def calc(m1,s1,m2,s2):
    m=(n1*m1+n2*m2)/N
    var=((n1-1)*s1*s1+(n2-1)*s2*s2+n1*n2/N*(m1-m2)**2)/(N-1)
    return m,sqrt(var)
for label,(m1,s1,m2,s2,mt,st) in {'patients':(78.7,8.7,77.6,10.2,78.1,9.9),'caregivers':(65.3,12.4,64.0,11.5,64.7,12.0)}.items():
    m,sd=calc(m1,s1,m2,s2)
    low=calc(m1-.05,s1-.05,m2+.05,s2-.05)[1]
    high=calc(m1+.05,s1+.05,m2-.05,s2+.05)[1]
    assert mt+.05<m-.05 or mt-.05>m+.05
    assert st+.05<low or st-.05>high
    print(label, 'mean and SD', round(m,8),round(sd,8),'rounding',(m-.05,m+.05),(low,high))
assert (4*1,4*5)==(4,20)
assert 15.5>15 and 17>15
high0=(286,156)
high1=(297,159)
low0=(512-286,268-156)
low1=(527-297,277-159)
assert low0==(226,112) and low1==(230,118)
assert sum(high1)+sum(low1)-(sum(high0)+sum(low0))==24
assert (298+141,357+196)==(439,553) and 452+284+44==780
print('high change',(297-286,159-156),'lower change',(230-226,118-112))
