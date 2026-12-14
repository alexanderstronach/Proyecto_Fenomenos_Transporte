import numpy as np
import matplotlib.pyplot as plt

DIA = 86400.0

## colores usados en todas las figuras
color_enero = '#7b3294'
color_julio = '#2a9d8f'

#1. Gráfico de humedad media en el tiempo

## Grafico con el tiempo de los 4 casos estudiados
## resultados: Resultados de modelo numerico 
## M_obj: Humedad objetivo [kg/kg]
## ruta: Archivo donde se guarda la figura
def graficar_curvas(resultados, ruta, M_obj=0.25):
    fig, ax = plt.subplots(figsize=[6.5, 4.2])
    for (mes, d), r in resultados.items():
        color = color_enero if mes == 'Enero' else color_julio
        ls = '-' if d > 0.12 else '--'
        ax.plot(r['t']/DIA, r['M_med']*100, color=color, ls=ls, lw=2, label=f'{mes}, $d$ = {d*100:.0f} cm')
    ax.axhline(M_obj*100, color='k', lw=1)    #Linea cuando se llega a la humnedad promedio de 0.25
    ax.text(30, M_obj*100 + 1.5, 'leña seca (25 %)', fontsize=9, ha='right')    #Linea cuando se llega a la humnedad promedio de 0.25
    ax.set_xlabel('Tiempo $t$ [días]', size=11)
    ax.set_ylabel(r'Humedad media $M_{med}$ [%]', size=11)
    ax.set_ylim(0, None)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    plt.tight_layout()
    fig.savefig(ruta, dpi=150)
    return fig

#2. Grafico del perfil de humedad M al llegar a humedad objetivo

## Grafica la humedad de toda la grilla para analizar los porcentajes de humedad en cada sector del leño
## r: Resultado de resolver
## ruta: Archivo donde se guarda la figura
## titulo: Título del gráfico
def graficar_perfil(r, ruta, titulo):
    RR, ZZ = np.meshgrid(r['r']*100, r['z']*100, indexing='ij')
    fig, ax = plt.subplots(figsize=[5.5, 4.5])
    cpf = ax.contourf(RR, ZZ, r['M_t25']*100, 20, cmap='cividis')
    fig.colorbar(cpf, ax=ax, label='$M$ [%]')
    ax.set_xlabel('$r$ [cm]   ($r=R$)', size=11)
    ax.set_ylabel('$z$ [cm]   ($z=0$)', size=11)
    ax.set_title(titulo, fontsize=11)
    plt.tight_layout()
    fig.savefig(ruta, dpi=150)
    return fig

#3. Gráfico de independencia de grilla

## Grafica los distintos niveles de grillas para probar independencia de la grilla para el mes de enero con d=15cm
## Mallas: Listas de Nr y Nz para cada grilla
## t_25s: Lista en el tiempo en que se llega a la humedad objetivo en cada grilla de enero [dias]
## ruta: Archivo donde se guarda la figura
def graficar_grilla(mallas, t_25s, ruta):
    fig, ax = plt.subplots(figsize=[5, 3.6])
    etiquetas = [f'{nr}×{nz}' for nr, nz in mallas]
    ax.plot(range(len(mallas)), t_25s, 'o-', color=color_enero)
    ax.set_xticks(range(len(mallas)))
    ax.set_xticklabels(etiquetas)
    ax.set_xlabel(r'Nodos  [$N_r \times N_z$]')
    ax.set_ylabel('$t_{25}$ [días]')
    ax.set_title(r'Independencia de grilla (enero, $d$ = 15 cm)', fontsize=11)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    fig.savefig(ruta, dpi=150)
    return fig
  
#4. Comparación grafica de solucion numerica y solución analitica

## Gráfico para comparar la solución numerica que conseguimos con el solver y la solución analitica que usa un cilindro infinito para el mes de enero con d=15cm
## t: Tiempo [s]
## M_num: Humedad media numérica [kg/kg]
## M_an: Humedad media analítica [kg/kg]
## ruta: Archivo donde se guarda la figura
## M_obj: Humedad objetivo [kg/kg]
## n_p: Número de puntos numéricos a graficar
def graficar_validacion(t, M_num, M_an, ruta, M_obj=0.25, n_p=25):
    sp = max(1, int(len(t)/n_p))
    fig, ax = plt.subplots(figsize=[5.5, 3.8])
    ax.plot(t/Dia, M_an*100, 'k', lw=2, label='Analítica')
    ax.plot(t[::sp]/Dia, M_num[::sp]*100, 'o', color=color_enero, label='Numérica')
    ax.axhline(M_obj*100, color='gray', ls=':')
    ax.set_xlabel('Tiempo $t$ [días]')
    ax.set_ylabel(r'$M_{med}$ [%]')
    ax.set_title(r'Validación (enero, $d$ = 15 cm)', fontsize=11)
    ax.legend()
    ax.grid(alpha=0.3)
    plt.tight_layout()
    fig.savefig(ruta, dpi=150)
    return fig

#5. Balance de agua

## Grafica el flujo de agua que sale del leño y compara la masa de agua perdida con la integral del flujo
## t: Tiempo [s]
## Q: Flujo de agua que sale del leño [kg/s]
## perdida: Masa de agua perdida desde t = 0 [kg]
## integral: Integral en el tiempo del flujo de agua [kg]
## ruta: Archivo donde se guarda la figura
def graficar_balance(t, Q, perdida, integral, ruta):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=[10, 3.6])
    ax1.plot(t/Dia, Q*1000, color=color_enero, lw=2)
    ax1.set_xlabel('Tiempo $t$ [días]')
    ax1.set_ylabel('Flujo saliente $Q$ [g/s]')
    ax1.grid(alpha=0.3)
    ax2.plot(t/Dia, perdida, color=color_enero, lw=2, label='Pérdida de masa')
    ax2.plot(t/Dia, integral, 'k--', lw=1.5, label='Flujo integrado')
    ax2.set_xlabel('Tiempo $t$ [días]')
    ax2.set_ylabel('Agua [kg]')
    ax2.grid(alpha=0.3)
    ax2.legend()
    plt.tight_layout()
    fig.savefig(ruta, dpi=150)
    return fig
