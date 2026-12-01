import numpy as np
import matplotlib.pyplot as plt 

# Fuel pin geometry [m]
R_fuel=4.10e-3
R_gap=4.18e-3
R_clad=4.75e-3

# Proprieties
k_fuel=3.2 # [W/(m K)] 
h_gap=6500.0 # [W/(m^2 K)]
k_clad=16.5 # [W/(m K)]
h_conv=32000.0 # [W/(m^2 K)]

# Channel parameters
H=3.66 # active height [m]
H_e=3.90 # extrapolated height [m]
q_0=25000.0 # peak linear power [W/m]
m_dot=0.30 #coolant mass flow rate [kg/s]
cp=5500.0 # coolant specific heat [J/(kg K)]
T_in=290.0 # inlet temperature [C]

# Thermal resistances [(W m)/K]
R_conv=1.0/(2*np.pi*R_clad*h_conv)
R_cl=np.log(R_clad/R_gap)/(2*np.pi*k_clad)
R_g=1.0/(2*np.pi*R_fuel*h_gap)
R_f=1.0/(4*np.pi*k_fuel)

def q_lin(z)
    return q_0*np.cos(np.pi*z/H_e)

# Analytical solution
