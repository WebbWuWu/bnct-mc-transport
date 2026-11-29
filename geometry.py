import math

EPS=1e-9#单位 cm，「在面上」的门槛，离面距离小于它就按方向判 sense


class ZPlane:
    def __init__(self,z0):
        self.z0=z0
    def f(self,x,y,z):
        return z-self.z0
    def normal(self,x,y,z):
        return 0.0,0.0,1.0
    def distance(self,x,y,z,u,v,w,on_surf):
        if on_surf:
            return math.inf
        if w==0.0:
            return math.inf
        t=(self.z0-z)/w
        if t<=0:
            return math.inf
        else:
            return t

class Sphere:
    def __init__(self,x0,y0,z0,R):
        self.x0=x0
        self.y0=y0
        self.z0=z0
        self.R=R
    def f(self,x,y,z):
        dx=x-self.x0
        dy=y-self.y0
        dz=z-self.z0
        return (dx**2+dy**2+dz**2)-self.R**2
    def normal(self,x,y,z):
        dx=x-self.x0
        dy=y-self.y0
        dz=z-self.z0
        return 2*dx,2*dy,2*dz
    def distance(self,x,y,z,u,v,w,on_surf):
        dx=x-self.x0
        dy=y-self.y0
        dz=z-self.z0
        k=dx*u+dy*v+dz*w
        if on_surf:
            if k<0:
                return -2*k
            else:
                return math.inf
        fv=dx**2+dy**2+dz**2-self.R**2
        dirc=k**2-fv
        if dirc<0:
            return math.inf
        sq=math.sqrt(dirc)
        if fv<0:
            return -k+sq
        else:
            if k>=0:
                return math.inf
            else:
                return -k-sq
                
class ZCylinder:
    def __init__(self,x0,y0,R):
        self.x0=x0
        self.y0=y0
        self.R=R
    def f(self,x,y,z):
        dx=x-self.x0
        dy=y-self.y0
        return dx**2+dy**2-self.R**2
    def normal(self,x,y,z):
        dx=x-self.x0
        dy=y-self.y0
        return 2*dx,2*dy,0.0
    def distance(self, x, y, z, u, v, w, on_surf):
        dx=x-self.x0
        dy=y-self.y0
        a=u*u+v*v
        if a==0.0:
            return math.inf
        k=dx*u+dy*v
        if on_surf:
            if k<0:
                return -2*k/a
            else:
                return math.inf
        fv=dx**2+dy**2-self.R**2
        disc=k**2-a*fv
        if disc<0:
            return math.inf
        sq=math.sqrt(disc)
        if fv<0:
            return (-k+sq)/a
        else:
            if k>=0:
                return math.inf
            else:
                return (-k-sq)/a

def sense_of(surf,x,y,z,u,v,w):
    fv=surf.f(x,y,z)
    nx,ny,nz=surf.normal(x,y,z)
    nlen=math.sqrt(nx**2+ny**2+nz**2)
    if abs(fv)<EPS*nlen:
        dot=u*nx+v*ny+w*nz
        if dot>=0:
            return 1
        else:
            return -1
    else:
        if fv>=0:
            return 1
        else:
            return -1
        
def tokenize(text):
    text=text.replace("("," ( ")
    text=text.replace(")"," ) ")
    text=text.replace("&"," & ")
    text=text.replace("|"," | ")
    text=text.replace("~"," ~ ")
    return text.split()

class Leaf:
    def __init__(self,surf_id,sign):
        self.surf_id=surf_id
        self.sign=sign
    def value(self, surfs, x, y, z, u, v, w):
        return sense_of(surfs[self.surf_id],x,y,z,u,v,w)==self.sign

class Not:
    def __init__(self,child):
        self.child=child
    def value(self, surfs, x, y, z, u, v, w):
        return not self.child.value( surfs, x, y, z, u, v, w)
    
class And:
    def __init__(self,left,right):
        self.left=left
        self.right=right
    def value(self, surfs, x, y, z, u, v, w):
        return self.left.value(surfs, x, y, z, u, v, w) and self.right.value(surfs, x, y, z, u, v, w)

class Or:
    def __init__(self,left,right):
        self.left=left
        self.right=right
    def value(self, surfs, x, y, z, u, v, w):
        return self.left.value(surfs, x, y, z, u, v, w) or self.right.value(surfs, x, y, z, u, v, w)

def parse_unit(tokens):
    assert tokens,"表达式在这里断了：还缺一个单项"
    t=tokens.pop(0)
    if t=="~":
        return Not(parse_unit(tokens))
    if t=="(":
        node=parse_or(tokens)
        assert tokens and tokens[0]==")","括号没配对"
        tokens.pop(0)
        return node
    assert t[0] in "+-",f"这里要一个单项（~、( 或 带符号的面号），读到的是 {t}"
    if t[0]=="+":
        sign=1
    else:
        sign=-1
    surf_id = int(t[1:])
    return Leaf(surf_id, sign)

def parse_and(tokens):
    node=parse_unit(tokens)
    while tokens and tokens[0]=="&":
        tokens.pop(0)
        right=parse_unit(tokens)
        node=And(node,right)
    return node

def parse_or(tokens):
    node=parse_and(tokens)
    while tokens and tokens[0]=="|":
        tokens.pop(0)
        right=parse_and(tokens)
        node=Or(node,right)
    return node

def parse_region(text):
    tokens=tokenize(text)
    assert tokens,"区域表达式是空的"
    node=parse_or(tokens)
    assert not tokens,f"区域表达式 {text} 读完还剩 {tokens}：多了右括号，或者两个单项之间少了 & / |"
    return node

if __name__=="__main__":
    print(tokenize("-1&(+2|~-3)"))
    surfs = {1: Sphere(0.0, 0.0, 0.0, 3.0), 2: ZPlane(0.8)}
    cap = And(Leaf(1, -1), Leaf(2, 1))
    print(cap.value(surfs, 1.0, 0.5, 1.2, 0.0, 0.6, 0.8))
    print(cap.value(surfs, 1.0, 0.5, 0.3, 0.0, 0.6, 0.8))
    print(Not(Leaf(2, 1)).value(surfs, 1.0, 0.5, 0.3, 0.0, 0.6, 0.8))
    n = parse_unit(tokenize("~-3"))
    print(type(n).__name__, type(n.child).__name__, n.child.surf_id, n.child.sign)
    print(parse_unit(["+12"]).surf_id)
    t1 = parse_or(tokenize("-1 & +2 | -3"))
    print(type(t1).__name__, type(t1.left).__name__, type(t1.right).__name__, t1.right.surf_id)
    t2 = parse_or(tokenize("-1 & (+2 | -3)"))
    print(type(t2).__name__, type(t2.left).__name__, type(t2.right).__name__)
    t3 = parse_or(tokenize("-1 & +2"))
    print(t3.value(surfs, 1.0, 0.5, 1.2, 0.0, 0.6, 0.8))
    print(type(parse_region("~(-1 | +2) & -3")).__name__)
    parse_region("-1 +2")
