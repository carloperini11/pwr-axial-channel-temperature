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

def q_lin(z): 
    return q_0*np.cos(np.pi*z/H_e)

# Analytical solution
z_a=np.linspace(-H/2, H/2, 400)
A=q_0*H_e/(np.pi*m_dot*cp)
T_cool_exact=T_in+A*(np.sin(np.pi*z_a/H_e)+np.sin(np.pi*H/(2*H_e)))
T_clad_exact=T_cool_exact+q_lin(z_a)*R_conv
T_max_exact=T_cool_exact+q_lin(z_a)*(R_conv+R_cl+R_g+R_f)

# Position of maximum temperature
z_clad_exact=H_e/np.pi*np.arctan(A/(q_0*R_conv))
z_fuel_exact=H_e/np.pi*np.arctan(A/(q_0*(R_conv+R_cl+R_g+R_f)))

# 1D Finite-Volume energy balance 
N=100
z=np.linspace(-H/2, H/2, N+1)
dz=z[1]-z[0]
z_mid=0.5*(z[:-1]+z[1:])

T_cool=np.zeros(N+1)
T_cool[0]=T_in

for i in range(N):
    T_cool[i+1]=T_cool[i]+q_lin(z_mid[i])*dz/(m_dot*cp)

T_clad=T_cool+q_lin(z)*R_conv
T_max=T_cool+q_lin(z)*(R_conv+R_cl+R_g+R_f)

# Results
print(f"T_out (analytical): {T_cool_exact[-1]:.2f} C | T_out (numerical): {T_cool[-1]:.2f} C")

print(f"Max clad T: {T_clad.max():.1f} C at z={z_clad_exact*100:.1f} cm (analytical) / {z[np.argmax(T_clad)]*100:.1f} cm (numerical)")

print(f"Max fuel T: {T_max.max():.1f} C at z={z_fuel_exact*100:.1f} cm (analytical) / {z[np.argmax(T_max)]*100:.1f} cm (numerical)")

# Graphs
fig, (ax1, ax2)=plt.subplots(1, 2, figsize=(10, 4.5))

ax1.plot(z_a*100, T_cool_exact, 'b-', label='Coolant (analytical)')
ax1.plot(z_a*100, T_clad_exact, 'g-', label='Clad outer surface (analytical)')
ax1.plot(z*100, T_cool, 'ko', markersize=3, label='Finite volume')
ax1.plot(z*100, T_clad, 'ko', markersize=3, markevery=5)
ax1.axvline(z_clad_exact*100, color='gray', linestyle='--', linewidth=1)
ax1.set_xlabel('Axial position z [cm]')
ax1.set_ylabel('Temperature [°C]')
ax1.set_title('Coolant and clad temperature')
ax1.grid(True, alpha=0.3)
ax1.legend(loc='upper left')

ax2.plot(z_a*100, T_max_exact, 'r-', label='Fuel centerline (analytical)')
ax2.plot(z*100, T_max, 'ko', markersize=3, markevery=5, label='Finite volume')
ax2.axvline(z_fuel_exact*100, color='gray', linestyle='--', linewidth=1)
ax2.set_xlabel('Axial position z [cm]')
ax2.set_ylabel('Temperature [°C]')
ax2.set_title('Fuel Centerline')
ax2.grid(True, alpha=0.3)
ax2.legend()

fig.suptitle('Axial Temperature Distribution in a PWR Hot Channel')
plt.tight_layout()
plt.savefig('axial_profiles.png', dpi=200)
