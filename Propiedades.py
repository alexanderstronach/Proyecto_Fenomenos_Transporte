import numpy as np

# 1. DEFINCION DE PROPIEDADES

## 1.1 Humedad de equilibrio (Realizada con isoterma de sorción Hailwood-Horrobin)

## T_C : temperatura del aire [°C]
## HR  : humedad relativa [Fraccion]
## Se pasa el T_C de °C a F
def humedad_equilibrio(T_C, HR): 
    F = T_C*9.0/5.0 + 32.0
    W = 330.0 + 0.452*T + 0.00415*T**2
    K = 0.791 + 4.65e-4*T - 1.34*10**-6*T**2
    K1 = 6.34 + 7.75e-4*T - 9.3*10**-5*T**2
    K2 = 1.09 + 2.84e-2*T - 9.04*10**-5*T**2
    termino1 = K*HR/(1.0 - K*HR)
    termino2 = (K1*K*HR + 2.0*K1*K2*K**2*HR**2) / (1.0 + K1*K*h + K1*K2*K**2*HR**2)
    return (1800.0/W)*(termino1 + termino2)/100.0

## 1.2 Coeficiente de transferencia de masa efectivo (base M)

## Se calcula primero h_aire con Sherwood (sh) y se convierte a h_m = h_aire * rho_v_sat / (rho_s * dM/dHR) para devolver h_m y sh
## u: Velocidad del viento [m/s]
## d: Diámetro del trozo [m]
## rho_s: Densidad de la madera seca [kg/m**3]
## T_C: Temperatura del aire [°C]
## HR: Humedad relativa [Fraccion]
## nu: Viscosidad cinemática del aire [m**2/s]
## D_AB: Difusividad vapor–aire [m**2/s]
    def h_masa_efectivo(T_C, HR, u, d, rho_s):
    D_AB = 2.614*10**-5
    nu = 1.525*10**-5
    Re = u*d/nu
    Sc = nu/D_AB
    Sh = 0.3 + (0.62*Re**0.5*Sc**(1/3)/(1 + (0.4/Sc)**(2/3))**0.25*(1 + (Re/282000.0)**(5/8))**(4/5))
    h_aire = Sh*D_AB/d
    p_sat = 610.94*np.exp(17.625*T_C/(T_C + 243.04))    #Densidad de vapor saturado [kg/m3] (Magnus + gas ideal)
    rho_v_sat = p_sat*0.018015/(8.314*(T_C + 273.15))
    dM_dHR = (humedad_equilibrio(T_C, min(HR + 0.05, 0.99)) - humedad_equilibrio(T_C, max(HR - 0.05, 0.01))) / 0.1    #Comando para manetner HR dentro de 0 y 1
    return h_aire*rho_v_sat/(rho_s*dM_dHR), Sh
