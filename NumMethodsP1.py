import math
import random
import numpy as np

# Professor Gidea's one-variable equation provided on Canvas:
# MATH METHOD: 
# Given Orignial Equations: 
# Subtract 1st term:
#x - self.__l1(math.cos(t1)) = self.__l2(math.cos(t1+t2))
#y - self.__l1(math.sin(t1)) = self.__l2(math.sin(t1+t2))

# Square Both Sides: 
#(x - self.__l1(math.cos(t1)))**2 = (self.__l2**2)((math.cos(t1+t2)))**2
#(y - self.__l1(math.sin(t1)))**2 = (self.__l2**2)((math.sin(t1+t2)))**2

# Add Both Sides: 
#(x - self.__l1(math.cos(t1)))**2 + (y - self.__l1(math.sin(t1)))**2 - self.__l2**2 = 0
# This is an equation in one variable. 

# FOIL Both: 
# (x**2 - 2x(self.__l1(math.cos(t1)) + (self.__l1(math.cos(t1)))**2 + (y**2 - 2y(self.__l1(math.sin(t1)) +(self.__l1(math.cos(t1)))**2 - (self.__l2)**2 = 0

# Rewrite (combine cos and sin squared): 
# x**2 + y*2 - 2x(self.__l1(math.cos(t1)) - 2y(self.__l1(math.sin(t1)) + self.__l1**2 - self.__l2**2 = 0

# Solve for t1: 
# 2(self.__l1)(x*math.cos(t1) + y*math.sin(t1)) = x**2 + y*2 + self.__l1**2 - self.__l2**2
# (x*math.cos(t1) + y*math.sin(t1) = (x**2 + y*2 + self.__l1**2 - self.__l2**2) / (2(self.__l1))
# x + y*math.tan(t1) = (x**2 + y*2 + self.__l1**2 - self.__l2**2) / (2(self.__l1))
# y*math.tan(t1) = (x**2 + y*2 + self.__l1**2 - self.__l2**2) / (2(self.__l1)) - x
# math.tan(t1) = ((x**2 + y*2 + self.__l1**2 - self.__l2**2) / (2(self.__l1)))/y
# math.arctan(((x**2 + y*2 + self.__l1**2 - self.__l2**2) / (2(self.__l1)))/y) = t1


class Kinematics(object):
    
    def __init__(self, L1, L2):
        self.__l1 = L1
        self.__l2 = L2
    
    def forward(self, t1, t2): 
        
        x = self.__l1(math.cos(t1)) + self.__l2(math.cos(t1+t2))
        y = self.__l1(math.sin(t1)) + self.__l2(math.sin(t1+t2))
                                               
        return (x, y) 
    
    def inReach(self, x, y):
        # theta one can go from 0 to pi. theta 2 goes from pi to negative pi. 
        r1 = abs(self.__l1 - self.__l2)
        r2 = (self.__l1 + self.__l2)
        if y < 0: return False # cannot go through the floor
        r = math.sqrt(x**2 + y**2)
        
        if r < r1 or r > r2:
            return False
        return True       
        
    def inverse(self, x, y):
        
        # see if it is reachable: 
        r = math.sqrt(x**2 + y**2)        
        if self.inReach(x, y):
            
            # Compute t2 using the law of cosines:
            # Use Prof Gidea's hint. This is not Prof Gidea's hint!
            cos_t2 = (r**2 - self.__l1**2 - self.__l2**2) / (2 * self.__l1 * self.__l2)
            t2 = np.arccos(np.clip(cos_t2, -1.0, 1.0))  
            
            # Compute t1 using geometric functions
            k1 = self.__l1 + self.__l2 * np.cos(t2)
            k2 = self.__l2* np.sin(t2)
            
            t1a = np.arctan2(y, x) - np.arctan2(k2, k1)  
            t1b = np.arctan2(y, x) + np.arctan2(k2, k1)  
            
            return (t1a, t2), (t1b, t2)   
            
        return None
    
    def func(self, t2, r):
        # From earlier: Compute t2 using the law of cosines:
        # cos_t2 = (r**2 - L1**2 - L2**2) / (2 * L1 * L2)   
        output = np.cos(t2) - (r**2 - self.__l1**2 - self.__l2**2) / (2 * self.__l1 * self.__l2)
        return output
    
    def bisection(self, f, a, b, x, y, TOL = 1e-6, maxIter = 100):
        
        r = math.sqrt(x**2 + y**2)
        if self.func(a, r) * self.func(b, r) > 0:return None   
        
        n=1 # num iterations
        fa= f(a, r)
        fb= f(b, r)    
        
        while abs(a-b)>TOL and n < maxIter:
            c = (a+b)/2
            fc = f(c,r)   
            n += 1
            
            if np.sign(fc)*np.sign(fa)<0:
                b = c
                fb=fc
                
            else:
                a = c
                fa= fc
                
        c=(a+b)/2
        
        return c, n
    
    def bisectorMethod(self, x, y):
        r = math.sqrt(x**2 + y**2)
           
        if self.inReach(x, y):
           
            # Find t2 using the bisection method
            t2, iterations = self.bisection(lambda t: self.func(t, r), -math.pi, math.pi, x, y)
       
            if t2 is None: return None
            # should make a func for this
            k1 = self.__l1 + self.__l2 * np.cos(t2)
            k2 = self.__l2 * np.sin(t2)
            
            t1a = np.arctan2(y, x) - np.arctan2(k2, k1)  
            t1b = np.arctan2(y, x) + np.arctan2(k2, k1)  
                
            return (t1a, t2), (t1b, t2), iterations            
    
    # Professor Gidea's 
    def fixedPoint(self, g, guess, TOL = 1e-6, N = 100):
        #Fixed point algorithm 
            e = 1
            i = 0 # num iterations
            xi = []
            while(e > TOL and i < N):
                x=g(guess)            # fixed point equation
                e= np.abs(guess-x) # error at the current step
                x0=x
                #xi.append(x0)   # save the solution of the current step
                i= i + 1
            if e < TOL:
                print('Approximate fixed point', guess) 
                return guess, i
            else:
                print('The fixed point iteration diverges') 
                return None
            # return xi, i
    
    def fixedPointMethod(self, x, y, guess = math.pi/4):
        r = math.sqrt(x**2 + y**2)
        if self.inReach(x, y):
            
            def g(t2):
                return np.arccos((r**2 - self.__l1**2 - self.__l2**2) / (2 * self.__l1 * self.__l2))
                
            # Find t2 using the fixed point method
            t2, iterations = self.fixedPoint(g, guess)
            if t2 is None: return None
           
           # Compute t1:
            k1 = self.__l1 + self.__l2 * np.cos(t2)
            k2 = self.__l2 * np.sin(t2)     
            t1a = np.arctan2(y, x) - np.arctan2(k2, k1)  
            t1b = np.arctan2(y, x) + np.arctan2(k2, k1)  
                
            return (t1a, t2), (t1b, t2), iterations              
    
    def newton(self, f,Df,x0,TOL=1e-6,N=100):
        #Approximate solution of f(x)=0 by Newton's method.
        #Input
        #f : function
        #Df : derivative of f(x).
        #x0 :initial guess  
        #TOL1: stopping criteria 
        #N:  number of iterations 
        
        xn = x0
        for n in range(N): # n iterations
            fxn = f(xn)
            Dfxn = Df(xn)
            if Dfxn == 0:
                print('Zero derivative. No solution found.')
                return None
            xn = xn - fxn/Dfxn
            if abs(fxn/Dfxn) < TOL:
                print('Approximate solution', xn, 'after steps',n)
                return xn, n 
            
        print('Exceeded maximum iterations. No solution found.')
        return None  
    
    def newtonMethod(self, x, y, x0=math.pi/4):
        r = math.sqrt(x**2 + y**2)
        if self.inReach(x, y):
            
            def f(t2):
                return np.cos(t2) - ((r**2 - self.__l1**2 - self.__l2**2) / (2 * self.__l1* self.__l2))
            def df(t2):
                return -np.sin(t2)
            
            # Find t2 using Newton's method:
            t2, iterations = self.newton(f, df, x0)
            if t2 is None: return None
           
            k1 = self.__l1 + self.__l2 * np.cos(t2)
            k2 = self.__l2* np.sin(t2)     
            t1a = np.arctan2(y, x) - np.arctan2(k2, k1)  
            t1b = np.arctan2(y, x) + np.arctan2(k2, k1)  
                
            return (t1a, t2), (t1b, t2), iterations
        
        #def newtonMethod2Var(self, x, y):
         #   return 
        
        #def relError(self, measure, ans):
         #   rel = (abs(measure-ans)/ans)*100
          #  return rel
        
        #def absError(self, measure, ans):
         #   return abs(measure - ans)
        
            
       
        
#def experiment():
    #robot1 = Kinematics(5, 8) 
    #robot2 = Kinematics(10, 2) 
    #robot3 = Kinematics(4, 5) 
    
    #robots = [robot1, robot2, robot3]
    #points = [(-2, 5), (3, 6), (1, 8), (100, 100), (0, 0)]
    
    #for robot in robots: 
            #pair = (-2, 5)
            #b1, b2, bn = robot.bisectorMethod(pair[0], pair[1])
            #print("bisector method: solution 1: ", b1, ". solution 2: ", b2, ".")
            #print("Found in ", bn , "iterations. ")
            #f1, f2, fn = robot.fixedPointMethod(pair[0], pair[1])
            #print("fixed-point method: solution 1: ", f1, ". solution 2: ", f2, ".")
            #print("Found in ", fn , "iterations. ")            
            #n1, n2, nn = robot.newtonMethod(pair[0], pair[1])
            #print("newton method: solution 1: ", n1, ". solution 2: ", n2, ".")
            #print("Found in ", nn , "iterations. ")  
    #for robot in robots: 
            #pair = (3, 6)
            #b1, b2, bn = robot.bisectorMethod(pair[0], pair[1])
            #print("bisector method: solution 1: ", b1, ". solution 2: ", b2, ".")
            #print("Found in ", bn , "iterations. ")
            #f1, f2, fn = robot.fixedPointMethod(pair[0], pair[1])
            #print("fixed-point method: solution 1: ", f1, ". solution 2: ", f2, ".")
            #print("Found in ", fn , "iterations. ")            
            #n1, n2, nn = robot.newtonMethod(pair[0], pair[1])
            #print("newton method: solution 1: ", n1, ". solution 2: ", n2, ".")
            #print("Found in ", nn , "iterations. ")  
    #for robot in robots: 
            #pair = (1, 8)
            #b1, b2, bn = robot.bisectorMethod(pair[0], pair[1])
            #print("bisector method: solution 1: ", b1, ". solution 2: ", b2, ".")
            #print("Found in ", bn , "iterations. ")
            #f1, f2, fn = robot.fixedPointMethod(pair[0], pair[1])
            #print("fixed-point method: solution 1: ", f1, ". solution 2: ", f2, ".")
            #print("Found in ", fn , "iterations. ")            
            #n1, n2, nn = robot.newtonMethod(pair[0], pair[1])
            #print("newton method: solution 1: ", n1, ". solution 2: ", n2, ".")
            #print("Found in ", nn , "iterations. ") 
    #for robot in robots: 
            #pair = (1, 8)
            #b1, b2, bn = robot.bisectorMethod(pair[0], pair[1])
            #print("bisector method: solution 1: ", b1, ". solution 2: ", b2, ".")
            #print("Found in ", bn , "iterations. ")
            #f1, f2, fn = robot.fixedPointMethod(pair[0], pair[1])
            #print("fixed-point method: solution 1: ", f1, ". solution 2: ", f2, ".")
            #print("Found in ", fn , "iterations. ")            
            #n1, n2, nn = robot.newtonMethod(pair[0], pair[1])
            #print("newton method: solution 1: ", n1, ". solution 2: ", n2, ".")
            #print("Found in ", nn , "iterations. ") 
    #for robot in robots: 
            #pair = (0, 0)
            #b1, b2, bn = robot.bisectorMethod(pair[0], pair[1])
            #print("bisector method: solution 1: ", b1, ". solution 2: ", b2, ".")
            #print("Found in ", bn , "iterations. ")
            #f1, f2, fn = robot.fixedPointMethod(pair[0], pair[1])
            #print("fixed-point method: solution 1: ", f1, ". solution 2: ", f2, ".")
            #print("Found in ", fn , "iterations. ")            
            #n1, n2, nn = robot.newtonMethod(pair[0], pair[1])
            #print("newton method: solution 1: ", n1, ". solution 2: ", n2, ".")
            #print("Found in ", nn , "iterations. ") 
def main():
    # Function defines three robots with various arm lengths. 
    # If the methods work, so should this. 
    robot1 = Kinematics(5, 8) 
    robot2 = Kinematics(10, 2) 
    robot3 = Kinematics(4, 5) 
    
    points = [(-2, 5), (3, 6), (1, 8), (100, 100), (0, 0)]
    
    for point in points: 
        print(str(point))
        print("inverse:")
        print(robot1.inverse(point[0], point[1]))
        print(robot2.inverse(point[0], point[1]))
        print(robot3.inverse(point[0], point[1]))
        print("newton:")
        print(robot1.newtonMethod(point[0], point[1]))
        print(robot2.newtonMethod(point[0], point[1]))
        print(robot3.newtonMethod(point[0], point[1]))
        print("fixed-point:")
        print(robot1.fixedPointMethod(point[0], point[1]))
        print(robot2.fixedPointMethod(point[0], point[1]))
        print(robot3.fixedPointMethod(point[0], point[1]))        
        print("bisector:")       
        print(robot1.bisectorMethod(point[0], point[1]))
        print(robot2.bisectorMethod(point[0], point[1]))
        print(robot3.bisectorMethod(point[0], point[1]))        
       
           
main()
    