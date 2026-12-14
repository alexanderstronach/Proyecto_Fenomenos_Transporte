import numpy as np
from scipy.special import j0, j1


# 1. DEFINICION DE PROPIEDADES

## 1.1 Humedad de equilibrio (Realizada con isoterma de sorción Hailwood-Horrobin)

## T_C : temperatura del aire [°C]
## HR  : humedad relativa [Fraccion]
## Se pasa el T_C de °C a F
def humedad_equilibrio(T_C, HR): 
    F = T_C*9.0/5.0 + 32.0
    W = 330.0 + 0.452*F + 0.00415*F**2
    K = 0.791 + 4.65*10**-4*F - 1.34*10**-6*F**2
    K1 = 6.34 + 7.75*10**-4*F - 9.3*10**-5*F**2
    K2 = 1.09 + 2.84*10**-2*F - 9.04*10**-5*F**2
    termino1 = K*HR/(1.0 - K*HR)
    termino2 = (K1*K*HR + 2.0*K1*K2*K**2*HR**2) / (1.0 + K1*K*HR + K1*K2*K**2*HR**2)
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
    p_sat = 610.94*np.exp(17.625*T_C/(T_C + 243.04))    #Presion de vapor saturado [Pa]
    rho_v_sat = p_sat*0.018015/(8.314*(T_C + 273.15))    #Densidad de vapor ideal saturado [kg/m3]
    dM_dHR = (humedad_equilibrio(T_C, HR + 0.05) - humedad_equilibrio(T_C, HR - 0.05)) / 0.1    #Derivada centada
    h_m = h_aire*rho_v_sat/(rho_s*dM_dHR)
    return h_m, Sh


# 2. Solver numérico

## 2.1 Funciones para resolver función principal

## Paso de tiempo maximo para que FTCS sea estable
## D: Difusividad efectiva de humedad [m2/s]
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
def dt_max(D, dr, dz):
    return 1.0 / (2*D/dr**2 + 2*D/dz**2)
    
## Regla del trapecio
## f: Vector con los valores de la función en cada tiempo
## dx: Tamaño de cada grilla individual
def trapecio(f, dx):
    return np.sum((f[:-1] + f[1:]) / 2 * dx)

## Humedad media del leño
## M: Arreglo 2-D con la humedad en cada nodo M[i, j] [kg/kg]
## r: Vector de coordenadas radiales  [m]
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
## R: Radio total del leño [m]
## L: Largo total del leño [m]
def humedad_media(M, r, dr, dz, R, L):
    Nz = M.shape[1]
    Int_r = np.zeros(Nz)        # Integral en r para cada posición z
    for j in range(Nz):
        Int_r[j] = trapecio(M[:, j]*r, dr)
    return trapecio(Int_r, dz)/(R**2/2*L/2)

## Flujo de agua que sale del leño completo hacia el aire
## M: Arreglo 2-D con la humedad en cada nodo [kg/kg]
## r: Vector de coordenadas radiales [m]     
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
## R: Radio total del leño [m]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_eq: Humedad de equilibrio [kg/kg]
## rho_s: Densidad de la madera seca [kg/m**3]
## sellado: True si las caras de corte no intercambian agua
def flujo_agua(M, r, dr, dz, R, h_m, M_eq, rho_s, sellado=False): 
    Q_manto = 2*np.pi*R * rho_s*h_m * trapecio(M[-1, :] - M_eq, dz)    # Agua sale por el manto
    if sellado:
        Q_cara = 0
    else:
        Q_cara = 2*np.pi * rho_s*h_m * trapecio((M[:, 0] - M_eq)*r, dr)    # Agua que sale por una cara
    return 2*(Q_manto + Q_cara)        # Multiplicamos por 2 ya que el dominio es la mitad del leño

## Integral acumulada en el tiempo con la regla del trapecio para comparar posteriormente con pedrida de agua en balance
## f: Vector con los valores de la función en cada tiempo
## t: Vector de tiempos [s]
def integral_acumulada(f, t):
    I = np.zeros(len(t))
    for k in range(1, len(t)):
        I[k] = I[k-1] + (f[k] + f[k-1])/2*(t[k] - t[k-1])
    return I
    
## Condiciones de borde
## M: Matriz de humedades [kg/kg]
## dr: Tamaño de cada grilla individual en eje r [m]
## dz: Tamaño de cada grilla individual en eje z [m]
## D: Difusividad efectiva de humedad [m2/s]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_eq: Humedad de equilibrio [kg/kg]
## sellado: True si las caras de corte no intercambian agua
def condiciones_borde(M, dr, dz, D, h_m, M_eq, sellado):
    M[0, :] = (4*M[1, :] - M[2, :])/3    # CB1
    beta_r = 2*dr*h_m/D    # CB2 
    beta_z = 2*dz*h_m/D    # CB3
    M[-1, :] = (4*M[-2, :] - M[-3, :] + beta_r*M_eq)/(3 + beta_r)    # CB2
    if sellado:
        M[:, 0] = (4*M[:, 1] - M[:, 2])/3    # Cara de corte sellada (solo para validar)
    else:
        M[:, 0] = (4*M[:, 1] - M[:, 2] + beta_z*M_eq)/(3 + beta_z)    # CB3
    M[:, -1] = (4*M[:, -2] - M[:, -3])/3    # CB4
    return M
    
##2.2 Función principal

## Resuelve problema con FTCS para todos los nodos interiores
## Retorna dict con: t [s], M_med, t_25 [s], M_max25 , campo_25, m_agua [kg], Q_agua [kg/s], r, z y campos guardados.
## R: Radio total del leño [m]
## L: Largo total del leño [m]
## D: Difusividad efectiva de humedad [m**2/s]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_0: Humedad inicial [kg/kg]
## M_eq: Humedad de equilibrio [kg/kg]
## Nr: Numero de nodos en eje r
## Nz: Numero de nodos en eje z
## dt: Paso del tiempo [s]
## t_fin: Tiempo final de la simulacion [s]
## rho_s: Densidad de la madera seca [kg/m**3]
## M_obj: Humedad objetiva a la que queremos llegar [kg/kg]
## sellado: True implica que las caras de corte no tienen intercambio
def resolver(R, L, D, h_m, M_0, M_eq, Nr, Nz, dt, t_fin, rho_s, M_obj=0.25, sellado=False):
    ## Creacion de la grilla
    r = np.linspace(0, R, Nr)    
    z = np.linspace(0, L/2, Nz)    
    dr = R/(Nr - 1)    
    dz = (L/2)/(Nz - 1)

    ## Criterio de estabilidad de FTCS
    if dt > dt_max(D, dr, dz):
        print("dt es inestable, el máximo es", dt_max(D, dr, dz), "s")
        return None
    
    ## Radio de los nodos interiores
    r_int = np.zeros((Nr - 2, Nz - 2))
    for j in range(Nz - 2):
        r_int[:, j] = r[1:-1]

    ## Condición inicial y de borde
    M = np.ones((Nr, Nz))*M_0
    M = condiciones_borde(M, dr, dz, D, h_m, M_eq, sellado)    #Humedad inicial uniforme en todo el leño
    V = np.pi*R**2*L    # Volumen leño

    ## Iteración FTCS
    t = 0
    t_lista = [0] 
    M_med_lista = [humedad_media(M, r, dr, dz, R, L)]
    Q_lista = [flujo_agua(M, r, dr, dz, R, h_m, M_eq, rho_s, sellado)]
    t_25 = np.nan    
    M_max25 = np.nan    
    M_t25 = None    

    while t < t_fin:
        M_old = np.copy(M)
        d2M_dr2 = (M_old[2:, 1:-1] - 2*M_old[1:-1, 1:-1] + M_old[:-2, 1:-1])/dr**2    # Derivadas centradas
        dM_dr = (M_old[2:, 1:-1] - M_old[:-2, 1:-1])/(2*dr)    # Derivadas centradas
        d2M_dz2 = (M_old[1:-1, 2:] - 2*M_old[1:-1, 1:-1] + M_old[1:-1, :-2])/dz**2    # Derivadas centradas
        M = np.copy(M_old)
        M[1:-1, 1:-1] = M_old[1:-1, 1:-1] + dt*D*(d2M_dr2 + dM_dr/r_int + d2M_dz2)    # Aplicación de FTCS
        M = condiciones_borde(M, dr, dz, D, h_m, M_eq, sellado)    # CB para nuevo M
        t = t + dt
        M_med = humedad_media(M, r, dr, dz, R, L) #Humedad media
        t_lista.append(t)
        M_med_lista.append(M_med)
        Q_lista.append(flujo_agua(M, r, dr, dz, R, h_m, M_eq, rho_s, sellado))    #Flujo de agua
        
        if np.isnan(t_25) and M_med <= M_obj:   ## Momento en que M_med llega al objetivo de 0.25
            M_med_ant = M_med_lista[-2]
            f = (M_med_ant - M_obj)/(M_med_ant - M_med)    # Fracción del paso en que se cruza M_obj
            t_25 = (t - dt) + f*dt
            M_t25 = (1 - f)*M_old + f*M
            M_max25 = np.max(M_t25)

    ## Convertimos las listas en vectores
    t_lista = np.array(t_lista)
    Q_lista = np.array(Q_lista)
    M_med_lista = np.array(M_med_lista) 
    m_agua = rho_s*V*M_med_lista
    
    return { 't':t_lista, 'M_med':M_med_lista, 't_25':t_25, 'M_max25':M_max25, 'M_t25':M_t25, 'm_agua':m_agua, 'Q_agua':Q_lista, 'r':r, 'z':z}


# 3. Solución analítica para validar solver

## Ecuación de los valores propios del cilindro
## x: Valor donde se evalúa la ecuación
## Bi: Biot de masa
def valores_propios(x, Bi):
    return x*j1(x) - Bi*j0(x)

## Método de bisección para encontrar una raíz de f entre a y b
## f: Función
## a: Extremo inferior de intervalo 
## b: Extremo superior del intervalo
## n_iter: Número de iteraciones
def biseccion(a, b, Bi, n_iter):
    for k in range(n_iter):
        c = (a + b)/2
        if valores_propios(a, Bi)*valores_propios(c, Bi) <= 0:
            b = c
        else:
            a = c
    return (a + b)/2

## Humedad media de un cilindro infinito con borde convectivo
## t: Vector de tiempos [s]
## R: Radio total del leño [m]
## D: Difusividad efectiva de humedad [m**2/s]
## h_m: Coeficiente de transferencia de masa [m/s]
## M_0: Humedad inicial [kg/kg]
## M_eq: Humedad de equilibrio [kg/kg]
## n_terminos: Número de términos de la serie
def analitica_radial(t, R, D, h_m, M_0, M_eq, n_terminos):
    n_terminos = 40
    Bi = h_m*R/D
    # Recorre x y donde la ecuación cambia de signo, se busca la raíz con bisección
    raices = []
    paso = 0.01
    x = paso
    while len(raices) < n_terminos:
        if valores_propios(x, Bi)*valores_propios(x + paso, Bi) < 0:
            raices.append(biseccion(x, x + paso, Bi))
        x = x + paso
    theta = np.zeros(len(t))    # Suma de la serie entera
    Fo = D*t/R**2    #Fourier
    for n in range(n_terminos):
        lam = raices[n]  
        coef = 4*Bi**2/(lam**2*(lam**2 + Bi**2))    # Coeficiente del término n
        theta = theta + coef*np.exp(-lam**2*Fo)    # Se suma el término n en todos los tiempos
    return M_eq + (M_0 - M_eq)*theta
