import sys
gro=sys.argv[1]; cut=float(sys.argv[2]) if len(sys.argv)>2 else 0.26
L=open(gro).read().splitlines(); n=int(L[1])
A=[]
for l in L[2:2+n]:
    A.append((l[5:10].strip(), l[10:15].strip(), int(l[15:20]),
              float(l[20:28]), float(l[28:36]), float(l[36:44])))
zn=[a for a in A if a[1]=="ZN" or a[0]=="ZN"][0]
def d(a,b): return ((a[3]-b[3])**2+(a[4]-b[4])**2+(a[5]-b[5])**2)**0.5
print("ZN", zn[2])
lig=set(a[0] for a in A if a[0] in ("MOL","ETO","COX"))
for a in A:
    if a[0] in lig and a[1] in ("O1","O2","O3","S1","N1","C1"):
        print("LIG %d %s %s %.2f" % (a[2], a[0], a[1], 10*d(a,zn)))
for a in A:
    if a[0] in lig or a[0] in ("SOL","NA","CL","ZN"): continue
    dd=d(a,zn)
    if dd<=cut:
        print("COORD %d %s %s %.2f" % (a[2], a[0], a[1], 10*dd))
