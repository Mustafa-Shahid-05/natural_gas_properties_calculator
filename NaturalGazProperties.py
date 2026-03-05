import numpy as np
from scipy.optimize import newton



class CriticalProperties : 
    
    def __init__ (self, composition ):
        # Default values for special components
        self.yCO2 = self.PcCO2 = self.TcCO2 = 0
        self.yH2S = self.PcH2S = self.TcH2S = 0
        self.yN2  = self.PcN2  = self.TcN2  = 0
        self.yC7  = self.PcC7  = self.TcC7  = 0
        
        self.y    = []
        self.Pc   = []
        self.Tc   = []
        self.M    = []
        self.yLW  = []
        self.PcLW = []
        self.TcLW = []
        
        for comp, prop in composition.items(): 
            self.y.append(prop["y"])
            self.Pc.append(prop["Pc"])
            self.Tc.append(prop["Tc"])
            self.M.append(prop["M"])
            match comp.upper():
                case "CO2":
                    self.yCO2 = prop["y"]
                    self.PcCO2 = prop["Pc"]
                    self.TcCO2 = prop["Tc"]
            
                case "H2S":
                    self.yH2S = prop["y"]
                    self.PcH2S = prop["Pc"]
                    self.TcH2S = prop["Tc"]
            
                case "N2":
                    self.yN2 = prop["y"]
                    self.PcN2 = prop["Pc"]
                    self.TcN2 = prop["Tc"]
                
                case "C7":
                    self.yC7 = prop["y"]
                    self.PcC7 = prop["Pc"]
                    self.TcC7 = prop["Tc"]
                case _ : 
                    self.yLW.append(prop["y"])
                    self.PcLW.append(prop["Pc"])
                    self.TcLW.append(prop["Tc"])
                    

            
            
        self.Tc = sum (yi*Tci for yi,Tci in zip(self.y,self.Tc))
        self.Pc = sum (yi*Pci for yi,Pci in zip(self.y,self.Pc))
        self.Ma = sum (yi*Mi  for yi,Mi  in zip(self.y,self.M ))
        self.den = self.Ma/28.97
        
            
        
    def Standing(self): 
        Ppc = 709.604 - 58.718*self.den
        Tpc = 170.491 + 307.344*self.den
        return Ppc , Tpc 
    
    def Sutton (self):
        M_air = 28.97
        M_H2S = 34.08
        M_CO2 = 44.01
        M_N2  = 28.01

        yHC = 1 - self.yH2S - self.yCO2 - self.yN2
        denHC = (self.den * M_air -
                 (self.yH2S * M_H2S +
                  self.yCO2 * M_CO2 +
                  self.yN2  * M_N2)) / (yHC * M_air)
        
        PcHC = 744   - 125.4 * denHC +  5.9 * (denHC**2)
        TcHC = 164.3 + 375.7 * denHC - 67.7 * (denHC**2)
        return PcHC , TcHC
    
    def WichertAziz (self): 
        
        Tc = self.Tc
        Pc = self.Pc
        
        Y_A = self.yCO2 + self.yN2
        Y_H = self.yH2S
        eps = 120 * (Y_A ** (0.9) - Y_A ** (1.6)) + 15 * (Y_H**(0.5) - Y_H**(4))
        
        Tpc = Tc - eps
        Ppc = Pc*Tpc/(Tc + eps * Y_H * (1-Y_H))
        return Ppc , Tpc 
    
    def Carr_kobayashi_Burrows (self): 
        Tpc = self.Tc -  80 * self.yCO2 + 130 * self.yH2S - 250 * self.yN2
        Ppc = self.Pc - 440 * self.yCO2 + 600 * self.yH2S - 170 * self.yN2
        return Ppc , Tpc
    def Elsharkawy(self):
        a = [-0.04027993 , 0.881709332 , 0.800591625 , 1.037850321 , 1.059063178]
        b = [-0.77642332 , 1.030721752 , 0.734009058 , 0.909963446 , 0.888959152]
    
        # Light components sum
        lighSum_J  = sum(yi*(Tci/Pci) for (yi, Tci, Pci) in zip(self.yLW, self.TcLW, self.PcLW) if Pci != 0)
        Heavyterm  = a[0] + a[1] * (self.yC7 * (self.TcC7/self.PcC7) if self.PcC7 != 0 else 0)
        N2term     = a[2] * self.yN2 * (self.TcN2/self.PcN2 if self.PcN2 != 0 else 0)
        CO2term    = a[3] * self.yCO2 * (self.TcCO2/self.PcCO2 if self.PcCO2 != 0 else 0)
        H2Sterm    = a[4] * self.yH2S * (self.TcH2S/self.PcH2S if self.PcH2S != 0 else 0)
        J = lighSum_J + Heavyterm + N2term + CO2term + H2Sterm
    
        # Light components sum for K
        lighSum_K = sum(yi*(Tci/(Pci**0.5)) for (yi, Tci, Pci) in zip(self.yLW, self.TcLW, self.PcLW) if Pci != 0)
        Heavyterm  = b[0] + b[1] * (self.yC7 * (self.TcC7/(self.PcC7**0.5)) if self.PcC7 != 0 else 0)
        N2term     = b[2] * self.yN2 * (self.TcN2/(self.PcN2**0.5) if self.PcN2 != 0 else 0)
        CO2term    = b[3] * self.yCO2 * (self.TcCO2/(self.PcCO2**0.5) if self.PcCO2 != 0 else 0)
        H2Sterm    = b[4] * self.yH2S * (self.TcH2S/(self.PcH2S**0.5) if self.PcH2S != 0 else 0)
        K = lighSum_K + Heavyterm + N2term + CO2term + H2Sterm
    
        if J == 0:
            return None, None  # Or some fallback value
        Tpc = (K**2)/J
        Ppc = Tpc/J
        return Ppc, Tpc
            
        
    
    
    
    
        







class zFactor :
    def __init__(self , ppr , tpr):
        self.ppr = ppr 
        self.tpr = tpr 
    def papayJ (self):
        a = 3.53
        b = 0.9813
        c = 0.274
        d = 0.8157
        z = 1 - (a*self.ppr / (10**(b*self.tpr))) + ((c*self.ppr**2)/(10**(d*self.tpr)))
        return z
    def hallYarbough(self):
        t = 1 / self.tpr
        ppr = self.ppr

        X1 = -0.06125 * t * ppr * np.exp(-1.2 * (1 - t**2))
        X2 = 14.76 * t - 9.76 * t**2 + 4.58 * t**3
        X3 = 90.7 * t - 242.2 * t**2 + 42.4 * t**3
        X4 = 2.18 + 2.82 * t

        def F(Y):
            return X1 + (Y + Y**2 + Y**3 - Y**4) / (1 - Y)**3 - X2 * Y**2 + X3 * Y**X4

        def Fprime(Y):
            
            term1 = (1 + 4*Y + 4*Y**2 - 4*Y**3 + Y**4) / (1 - Y)**4
            term2 = -2 * X2 * Y
            term3 = X3 * X4 * Y**(X4 - 1)
            return term1 + term2 + term3

        Y0 = 0.0125 * ppr * t * np.exp(-1.2 * (1 - t**2))
        Y = newton(F, x0=Y0, fprime=Fprime)
        z = -X1 / Y
        return z
    def dranchukAbuKassem (self):
        ppr = self.ppr
        tpr = self.tpr
        A1 = 0.3262
        A2 = -1.0700
        A3 = -0.5339
        A4 = 0.01569
        A5 = -0.05165
        A6 = 0.5475
        A7 = -0.7361
        A8 = 0.1884
        A9 = 0.1056
        A10 = 0.6134
        A11 = 0.7210
        
        def f(rho):
            term1 = A1 + A2/tpr + A3/(tpr**2) + A4/(tpr**4) + A5/(tpr**5)
            term2 = A6 + A7/tpr + A8/(tpr**2)
            term3 = A9 * (A7/tpr + A8/(tpr**2))
            return term1*rho + term2*(rho**2) - term3*(rho**5)+A10 * (1 + A11*(rho**2)) * (((rho**2)*np.exp(A11 * (rho**2)))/(tpr**3)) + 1 - (0.27*ppr)/(rho*tpr) 
        rho_0 = (0.27*ppr)/tpr
        rho_r = newton(f, x0 = rho_0)
        z = (0.27*ppr)/(rho_r*tpr)
        return z
    
        
        
        
        
        
'''
z = zFactor (ppr = 5 , tpr = 3)
zPapay = z.papayJ()
zHall = z.hallYarbough()
zDak = z.dranchukAbuKassem()

print (f"papay = {zPapay:.4f} , hall = {zHall:.4f} , dranchuk = {zDak:.4f}")        
'''
        
            
        
            
            
            
            
            
            
      
    
        
    
