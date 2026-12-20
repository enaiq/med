from math import atan, cos, pi, sqrt
from json import dumps
n,m=41,45
rows={'T1':(28.61,1.45,27.89,1.5),'T4':(26.34,1.76,24.38,1.48),'T5':(27.71,1.69,26.51,1.36),'social_T1':(2.95,.42,2.87,.55),'paranoia_T5':(2.37,.34,2.67,.38),'pump_use':(9.49,1.80,12.78,3.46)}
def p(t,df):
    def integral(a,b):
        h=(b-a)/4096
        return h/3*sum((1 if i in (0,4096) else 4 if i%2 else 2)*cos(a+i*h)**(df-1) for i in range(4097))
    return integral(atan(abs(t)/sqrt(df)),pi/2)/integral(0,pi/2)
def test(a,s,b,d):
    u,v=s*s/n,d*d/m
    t=(a-b)/sqrt(((n-1)*s*s+(m-1)*d*d)/(n+m-2)*(1/n+1/m))
    w=(a-b)/sqrt(u+v)
    q=(u+v)**2/(u*u/(n-1)+v*v/(m-1))
    return {'pooled':[t,n+m-2,p(t,n+m-2)],'Welch':[w,q,p(w,q)]}
out={k:test(*v) for k,v in rows.items()}
bounds=test(.71,1.455,0,1.55)
out['T1_rounding']={'pooled_p_upper':bounds['pooled'][2],'Welch_p_upper_using_df_40':p(bounds['Welch'][0],40)}
out['printed_interpersonal_t_at_df_84']=p(.967,84)
out['gap_T1_T4_T5']=[round(rows[k][0]-rows[k][2],2) for k in ('T1','T4','T5')]
assert .0264<out['T1']['pooled'][2]<.0266 and out['T1_rounding']['Welch_p_upper_using_df_40']<.035
print(dumps(out,ensure_ascii=False,indent=2))
