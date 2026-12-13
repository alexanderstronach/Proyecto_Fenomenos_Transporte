import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
from scipy.special import j0, j1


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


# 2. Solver numérico

## 2.1 Funciones para resolver función principal

##Paso de tiempo maximo para que FTCS sea estable
## D: Difusividad efectiva de humedad [m2/s]
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
def dt_max(D, dr, dz):
    return 1.0 / (2*D/dr**2 + 2*D/dz**2)
    
## Regla del trapecio
## f: Vector con los valores de la función en los nodos
## dx: Tamaño de cada grilla individual
def trapecio(f, dx):
    return np.sum((f[:-1] + f[1:]) / 2 * dx)

## Humedad media del leño
## M: Arreglo 2-D con la humedad en cada nodo M[i, j] [kg/kg]
## r_grilla: Vector de coordenadas radiales  [m]
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
## R: Radio total del leño [m]
## L: Largo total del leño [m]
def humedad_media(M, r_grilla, dr, dz, R, L):
    Int_r = np.array([trapecio(M[:, j]*r_grilla, dr) for j in range(M.shape[1])])    # Integral en r para cada posición z
    return trapecio(Int_r, dz)/(R**2/2*L/2)

## Flujo de agua que sale del leño completo hacia el aire
## M: Arreglo 2-D con la humedad en cada nodo [kg/kg]
## r_grilla: Vector de coordenadas radiales [m]     
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
## R: Radio total del leño [m]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_eq: Humedad de equilibrio [kg/kg]
## rho_s: Densidad de la madera seca [kg/m**3]
## sellado: True si las caras de corte no intercambian agua
def flujo_agua(M, r_grilla, dr, dz, R, h_m, M_eq, rho_s, sellado=False): 
    Q_manto = 2*np.pi*R * rho_s*hm * trapecio(M[-1, :] - M_eq, dz)
    if sellado:
        Q_cara = 0
    else:
        Q_cara = 2*np.pi * rho_s*hm * trapecio((M[:, 0] - M_eq)*r_grilla, dr)    # Agua que sale por una cara de corte
    return 2*(Q_manto + Q_cara)        # Multiplicamos por 2 ya que el dominio es la mitad del leño


##2.2 Función principal

## Resuelve problema con FCTS
## Retorna dict con: t [s], M_med, t_25 [s], M_max25 , campo_25, m_agua [kg], Q_agua [kg/s], r, z y campos guardados.
## R: Radio total del leño [m]
## L: Largo total del leño [m]
## D: Difusividad efectiva de humedad [m**2/s]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_0: Humedad inicial [kg/kg]
## M_eq: Humedad de equilibrio [kg/kg]
## M_obj: Humedad objetiva a la que queremos llegar [kg/kg]
## Nr: Numero de celdas en eje r [m]
## Nz: Numero de celdas en eje z [m]
## dt: Tiempo pasado [s]
## t_fin: Tiempo final de la simulacion [s]
## M_obj: Humedad objetivo [kg/kg]
## sellado: True -> caras de corte sin intercambio
## guardar: Cada cuantos pasos guardar M(r,z)
def resol 
def resolver(R, L, D, h_m, M_0, M_eq, Nr, Nz, dt, t_fin, M_obj=0.25, sellado=False, guardar=None):  
    ## Creacion de la grilla
    r = np.linspace(0, R, Nr)    
    z = np.linspace(0, L/2, Nz)    
    dr = R/(Nr - 1)    
    dz = (L/2)/(Nz - 1)

   ## Criterio de estabilidad de FCTS
    if dt > dt_max(D, dr, dz):
        raise ValueError("dt = %.0f s es inestable, el máximo es %.0f s" % (dt, dt_max(D, dr, dz)))
    
    ## Radio de los nodos interiores para 2-D
    r_int = r_grilla[1:-1, None]

    ## Condiciones de borde para grillas
    def condiciones_borde(M):
        M[0, :] = (4*M[1, :] - M[2, :])/3    # CB1
        beta_r = 2*dr*h_m/D
        beta_z = 2*dz*h_m/D    
        M[-1, :] = (4*M[-2, :] - M[-3, :] + beta_r*M_eq)/(3 + beta_r)    # CB2
        if sellado:
            M[:, 0] = (4*M[:, 1] - M[:, 2])/3
        else:
            M[:, 0] = (4*M[:, 1] - M[:, 2] + beta_z*M_eq)/(3 + beta_z) # CB3
        M[:, -1] = (4*M[:, -2] - M[:, -3])/3    #CB4
        return M

    ## Condición inicial 
    M = np.ones((Nr, Nz))*M_0
    M = condiciones_borde(M)    #Humedad inicial uniforme en todo el leño
    V = np.pi*R**2*L    # Volumen leño

    ## Iteración FCTS
    t = 0
    t_lista = [0] 
    M_media_lista = [humedad_media(M, r_grilla, dr, dz, R, L)]
    Q_lista = [flujo_agua(M, r_grilla, dr, dz, R, h_m, M_eq, rho_s, sellado)]
    t_vec = []
    M_num = []
    t_25 = np.nan    
    M_max25 = np.nan    
    M_t25 = None    

    while t < t_max:
        M_old = np.copy(M)
        d2M_dr2 = (M_old[2:, 1:-1] - 2*M_old[1:-1, 1:-1] + M_old[:-2, 1:-1])/dr**2
        dM_dr = (M_old[2:, 1:-1] - M_old[:-2, 1:-1])/(2*dr)
        d2M_dz2 = (M_old[1:-1, 2:] - 2*M_old[1:-1, 1:-1] + M_old[1:-1, :-2])/dz**2
        
        M_new = np.copy(M)
        M_new[1:-1, 1:-1] = M_old[1:-1, 1:-1] + dt*D*(d2M_dr2 + dM_dr/r_int + d2M_dz2)
        M = condiciones_borde(M_new)    #CB para nuevo M
        t += dt

        # Cantidades de interés
        M_media = humedad_media(M, r_grilla, dr, dz, R, L)
        t_lista.append(t)
        M_media_lista.append(M_media)
        Q_lista.append(flujo_agua(M, r_grilla, dr, dz, R, h_m, M_eq, rho_s, sellado))

        if write_interval and (t % write_interval) < 0.9*dt:
            M_num.append(np.copy(M))
            t_vec.append(t)

        if np.isnan(t25) and M_media <= M_obj:
            f = (M_media_lista[-2] - M_obj)/(M_media_lista[-2] - M_media)
            t25 = t - dt + f*dt
            M_t25 = (1 - f)*M_old + f*M
            M_max25 = M_t25.max()

    ## Convertimos las listas en vectores
    t_lista = np.array(t_lista)
    M_media_lista = np.array(M_media_lista)

    return dict(t=t_lista, M_media=M_media_lista, t_25=t_25, M_max25=M_max25, M_t25=M_t25, m_agua=rho_s*V*M_media_lista, Q_agua=np.array(Q_lista), r_grilla=r_grilla, z_grilla=z_grilla, M_num=M_num, t_vec=t_vec)


#3  Solución analítica para validar solver

## Resuelve la humedad media de un cilindro infinito con borde convectivo 
## t: Tiempo [s]
## R: Radio total del leño [m]
## D: Difusividad efectiva de humedad [m**2/s]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_0: Humedad inicial [kg/kg]
## M_eq: Humedad de equilibrio [kg/kg]
## n_terminos: Número de términos en serie que queremos
## Bi: Biot de masa
def analitica_radial(t, R, D, h_m, M_0, M_eq, n_terminos=40):
    Bi = h_m*R/D
    f = lambda x: x*j1(x) - Bi*j0(x)
    x = np.linspace(10**-6, 4*n_terminos + 10, 200000)
    y = f(x)
    cambios = np.where(np.sign(y[:-1]) != np.sign(y[1:]))[0][:n_terminos]
    lam = np.array([brentq(f, x[k], x[k+1]) for k in cambios])
    t = np.atleast_1d(t)
    coef = 4*Bi**2/(lam**2*(lam**2 + Bi**2))
    theta = (coef[:, None]*np.exp(-np.outer(lam**2, D*t/R**2))).sum(axis=0)    # Suma de la serie
    return M_eq + (M_0 - M_eq)*theta
