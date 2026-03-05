import numpy as np
import matplotlib.pyplot as plt

# =================================================================
# 1. CONFIGURACIÓN DE PARÁMETROS
# =================================================================
L  = 18.0           # Longitud del dominio [m]
dx = 0.05           # Paso espacial [m]
dt = 0.1            # Paso temporal [s]
v  = 0.01           # Velocidad de advección [m/s]
D  = 0.01           # Coeficiente de difusión [m^2/s]
t_end_min = 6       # Tiempo final en minutos
t_end = t_end_min * 60.0  # Tiempo final en segundos (360.0)

# Generación de Malla
Nx = int(L / dx) + 1
x = np.linspace(0, L, Nx)
Nt = int(t_end / dt) + 1

# Números adimensionales
r = v * dt / dx        # Número de Courant
s = D * dt / (dx**2)   # Número de Difusión

print(f"--- Parámetros de Simulación ---")
print(f"Courant (r): {r:.4f}")
print(f"Difusión (s): {s:.4f}")
print(f"Pasos de tiempo totales: {Nt}")

# =================================================================
# 2. DEFINICIÓN DE FUNCIONES (Condición Inicial y Analítica)
# =================================================================

def initial_condition(x):
    return np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)

def analytical_solution(x, t, v, D, L):

    lambda_decay = (v**2) / (4 * D) + (D * np.pi**2) / (L**2)
    spatial_part = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    time_part = np.exp(-lambda_decay * t)
    return spatial_part * time_part

# -------------------------------
# Esquemas numéricos
# -------------------------------
def solve_FTCS():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        c_new[1:-1] = (r/2 + s) * c[0:-2] + (1 - 2*s) * c[1:-1] + (-r/2 + s) * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new
    return c

def solve_FTBSCS():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        c_new[1:-1] = (r + s) * c[0:-2] + (1 - r - 2*s) * c[1:-1] + s * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new
    return c

# -------------------------------
# Resolver soluciones
# -------------------------------
c_ftcs = solve_FTCS()
c_ftbscs = solve_FTBSCS()
c_analytical = analytical_solution(x, t_end, v, D, L)

# -------------------------------
# Gráfica 1: Analítica vs FTCS
# -------------------------------
plt.figure(figsize=(10, 6))
plt.plot(x, c_analytical, color='red', linewidth=2.5, label='Solución Analítica')
plt.plot(x, c_ftcs, '--', color='purple', linewidth=2.0, label='FTCS')
plt.xlim(0, L)
plt.ylim(bottom=0)
plt.xlabel('Posición $x$ (m)', fontsize=12)
plt.ylabel('Concentración $c(x, t=6\\,\\mathrm{min})$', fontsize=12)
plt.title('Solución Analítica vs FTCS', fontsize=14)
plt.grid(True, linestyle='--', alpha=0.7)
plt.legend(fontsize=12)
plt.tight_layout()
plt.show()

# -------------------------------
# Gráfica 2: Analítica vs FTBSCS
# -------------------------------
plt.figure(figsize=(10, 6))
plt.plot(x, c_analytical, color='red', linewidth=2.5, label='Solución Analítica')
plt.plot(x, c_ftbscs, '--', color='blue', linewidth=2.0, label='FTBSCS')
plt.xlim(0, L)
plt.ylim(bottom=0)
plt.xlabel('Posición $x$ (m)', fontsize=12)
plt.ylabel('Concentración $c(x, t=6\\,\\mathrm{min})$', fontsize=12)
plt.title('Solución Analítica vs FTBSCS', fontsize=14)
plt.grid(True, linestyle='--', alpha=0.7)
plt.legend(fontsize=12)
plt.tight_layout()
plt.show()

import numpy as np
import matplotlib.pyplot as plt

# -------------------------------
# Parámetros físicos y numéricos
# -------------------------------
L  = 18.0           # Longitud del dominio [m]
dx = 0.05           # Paso espacial [m]
dt = 0.1            # Paso temporal [s]
v  = 0.01           # Velocidad de advección [m/s]
D  = 0.01           # Coeficiente de difusión [m^2/s]
t_end_min = 6       # Tiempo final en minutos
t_end = t_end_min * 60.0  # Tiempo final en segundos (360.0)

# Generación de Malla
Nx = int(L / dx) + 1
x = np.linspace(0, L, Nx)
Nt = int(t_end / dt) + 1

r = v * dt / dx
s = D * dt / (dx**2)


# -------------------------------
# Condición inicial: pulso gaussiano
# -------------------------------
def initial_condition(x):
    return np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)

def analytical_solution(x, t, v, D, L):

    lambda_decay = (v**2) / (4 * D) + (D * np.pi**2) / (L**2)
    spatial_part = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    time_part = np.exp(-lambda_decay * t)
    return spatial_part * time_part


# -------------------------------
# Esquema FTCS
# -------------------------------
def solve_FTCS():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        c_new[1:-1] = (r/2 + s) * c[0:-2] + (1 - 2*s) * c[1:-1] + (-r/2 + s) * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new
    return c

# -------------------------------
# Esquema FTBSCS (upwind para advección)
# -------------------------------
def solve_FTBSCS():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        c_new[1:-1] = (r + s) * c[0:-2] + (1 - r - 2*s) * c[1:-1] + s * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new
    return c

# -------------------------------
# Simulación
# -------------------------------
c_ftcs = solve_FTCS()
c_ftbscs = solve_FTBSCS()

# Comparación
c_ftcs = solve_FTCS()
c_ftbscs = solve_FTBSCS()
c_analytical = analytical_solution(x, t_end, v, D, L)

# Graficar
plt.figure(figsize=(10, 6))
plt.plot(x, c_analytical, color='red', linewidth=2.5, label='Solución Analítica')
plt.plot(x, c_ftcs, '--', color='purple', linewidth=2.0, label='FTCS')
plt.plot(x, c_ftbscs, '--', color='blue', linewidth=2.0, label='FTBSCS')
plt.xlim(0, L)
plt.ylim(bottom=0)
plt.xlabel('Posición $x$ (m)', fontsize=12)
plt.ylabel('Concentración $c(x, t=6\\,\\mathrm{min})$', fontsize=12)
plt.title('Solución Analítica vs FTCS y FTBSCS', fontsize=14)
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend(fontsize=12)
plt.tight_layout()
plt.show()

import numpy as np
import matplotlib.pyplot as plt

# -------------------------------
# Parámetros físicos y numéricos
# -------------------------------
L  = 18.0           # Longitud del dominio [m]
dx = 0.05           # Paso espacial [m]
dt = 0.1            # Paso temporal [s]
v  = 0.01           # Velocidad de advección [m/s]
D  = 0.01           # Coeficiente de difusión [m^2/s]
t_end = 360.0       # Tiempo final en segundos
plot_times = [60, 120, 180, 240, 300, 360] 

# Generación de Malla
Nx = int(L / dx) + 1
x = np.linspace(0, L, Nx)
Nt = int(t_end / dt) + 1

r = v * dt / dx
s = D * dt / (dx**2)

# -------------------------------
# Funciones base
# -------------------------------
def initial_condition(x):
    return np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)

# -------------------------------
# Simulación con captura de tiempos
# -------------------------------
# Diccionarios para guardar los perfiles en los tiempos de interés
results_ftcs = {}
results_ftbscs = {}

# Inicialización
c_ftcs = initial_condition(x)
c_ftbscs = initial_condition(x)

# Ciclo temporal
for n in range(Nt):
    t_curr = n * dt
    
    # Guardar si el tiempo actual está en plot_times (con tolerancia por flotantes)
    for pt in plot_times:
        if abs(t_curr - pt) < dt/2:
            results_ftcs[pt] = np.copy(c_ftcs)
            results_ftbscs[pt] = np.copy(c_ftbscs)

    # Esquema FTCS
    c_new_ftcs = np.zeros_like(c_ftcs)
    c_new_ftcs[1:-1] = (r/2 + s) * c_ftcs[0:-2] + (1 - 2*s) * c_ftcs[1:-1] + (-r/2 + s) * c_ftcs[2:]
    c_ftcs = c_new_ftcs
    
    # Esquema FTBSCS (Upwind)
    c_new_ftbscs = np.zeros_like(c_ftbscs)
    c_new_ftbscs[1:-1] = (r + s) * c_ftbscs[0:-2] + (1 - r - 2*s) * c_ftbscs[1:-1] + s * c_ftbscs[2:]
    c_ftbscs = c_new_ftbscs

# -------------------------------
# Gráfica 2D: Evolución Temporal
# -------------------------------
plt.figure(figsize=(12, 7))
colors = plt.cm.viridis(np.linspace(0, 0.8, len(plot_times)))

# Banderas para controlar la leyenda
first_ftcs = True
first_ftbscs = True

for i, pt in enumerate(plot_times):
    # Solo asignar label si es la primera vez que graficamos el método
    label_ftcs = 'FTCS' if first_ftcs else None
    label_ftbscs = 'FTBSCS' if first_ftbscs else None
    
    plt.plot(x, results_ftcs[pt], '-', color='purple', 
             linewidth=2.0, label=label_ftcs)
    plt.plot(x, results_ftbscs[pt], '--', color='blue', 
             linewidth=2.0, label=label_ftbscs)
    
    # Desactivar banderas después de la primera iteración
    first_ftcs = False
    first_ftbscs = False

plt.xlim(0, L)
plt.ylim(bottom=0)
plt.xlabel('Posición $x$ (m)', fontsize=12)
plt.ylabel('Concentración $c(x, t)$', fontsize=12)
plt.title('Esquema FTCS vs FTBSCS', fontsize=14)
plt.grid(True, linestyle='--', alpha=0.5)

# Ahora la leyenda solo mostrará una entrada por cada estilo de línea
plt.legend(fontsize=12)
plt.tight_layout()
plt.show()

# -------------------------------
# Gráficas 3D
# -------------------------------
from mpl_toolkits.mplot3d import Axes3D

# Tiempos de interés (en segundos): cada minuto desde t=60 s hasta t=360 s
times_to_save_sec = [60, 120, 180, 240, 300, 360]
save_steps = [int(t / dt) for t in times_to_save_sec if t <= t_end]
save_indices = {step: step * dt for step in save_steps}

# =================================================================
# 2. DEFINICIÓN DE FUNCIONES (Condición Inicial y Analítica)
# =================================================================

def initial_condition(x):
    return np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)


# ===================================================================
# Función para resolver FTCS y guardar en tiempos de interés
# ===================================================================
def solve_FTCS_3D():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    results = {}
    if 0 in save_indices:
        results[0] = c.copy()

    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        # Esquema FTCS: centrado en espacio para advección + FTCS para difusión
        c_new[1:-1] = (r/2 + s) * c[0:-2] + (1 - 2*s) * c[1:-1] + (-r/2 + s) * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new[:]
        if (n + 1) in save_indices:
            results[n + 1] = c.copy()
    return results

# ===================================================================
# Función para resolver FTBSCS y guardar en tiempos de interés
# ===================================================================
def solve_FTBSCS_3D():
    c = initial_condition(x)
    c[0] = 0.0
    c[-1] = 0.0
    results = {}
    if 0 in save_indices:
        results[0] = c.copy()

    c_new = np.zeros_like(c)
    for n in range(Nt - 1):
        # Esquema FTBS (upwind) para advección + FTCS para difusión
        c_new[1:-1] = (r + s) * c[0:-2] + (1 - r - 2*s) * c[1:-1] + s * c[2:]
        c_new[0] = 0.0
        c_new[-1] = 0.0
        c[:] = c_new[:]
        if (n + 1) in save_indices:
            results[n + 1] = c.copy()
    return results

# ===================================================================
# Resolver ambos esquemas
# ===================================================================

results_ftcs = solve_FTCS_3D()

results_ftbscs = solve_FTBSCS_3D()

# ===================================================================
# Preparar datos para gráficas 3D
# ===================================================================
# Tiempos guardados (en minutos)
t_vals = np.array(list(save_indices.keys())) * dt / 60.0  # convertir a minutos

# Matrices 3D: filas = tiempos, columnas = posiciones x
C_FTCS = np.array([results_ftcs[step] for step in save_indices.keys()])
C_FTBSCS = np.array([results_ftbscs[step] for step in save_indices.keys()])

# Mallas para plot_surface
T_3D, X_3D = np.meshgrid(t_vals, x, indexing='ij')

# ===================================================================
# Gráfica 3D: FTCS
# ===================================================================
fig1 = plt.figure(figsize=(8, 6))
ax1 = fig1.add_subplot(111, projection='3d')
surf1 = ax1.plot_surface(X_3D, T_3D, C_FTCS, cmap='viridis', rstride=10, cstride=2, edgecolor='none')
ax1.set_xlabel('x (m)', fontsize=12)
ax1.set_ylabel('t (min)', fontsize=12)
#ax1.set_zlabel('c(x,t)', fontsize=12)
ax1.set_title('Esquema FTCS', fontsize=14)
cbar1= fig1.colorbar(surf1, shrink=0.5, aspect=10, pad=0.1)
cbar1.set_label('c(x,t)', fontsize=12)

ax1.view_init(elev=30, azim=35)
plt.gca().invert_xaxis()
plt.tight_layout()
plt.show()

# ===================================================================
# Gráfica 3D: FTBSCS
# ===================================================================
fig2 = plt.figure(figsize=(8, 6))
ax2 = fig2.add_subplot(111, projection='3d')
surf2 = ax2.plot_surface(X_3D, T_3D, C_FTBSCS, cmap='viridis', rstride=10, cstride=2, edgecolor='none')
ax2.set_xlabel('x (m)', fontsize=12)
ax2.set_ylabel('t (min)', fontsize=12)
#ax2.set_zlabel('c(x,t)', fontsize=12)
ax2.set_title('Esquema FTBSCS', fontsize=14)
cbar2=fig2.colorbar(surf2, shrink=0.5, aspect=10, pad=0.1)
cbar2.set_label('c(x,t)', fontsize=12)

ax2.view_init(elev=30, azim=35)
plt.gca().invert_xaxis()
plt.tight_layout()
plt.show()

# ===================================================================
# 3. VERIFICACIÓN DE LAS CONDICIONES DE ESTABILIDAD
# ===================================================================
dt_max_ftcs = min(dx**2 / (2*D), 2*D / (v**2))
dt_max_ftbscs = 1.0 / (v/dx + 2*D/(dx**2))

print("\n--- Verificación de Estabilidad ---")
print(f"Paso de tiempo usado: Δt = {dt:.3f} s")
print(f"Δt_máx (FTCS): {dt_max_ftcs:.5f} s → {'ESTABLE' if dt <= dt_max_ftcs else 'INESTABLE'}")
print(f"Δt_máx (FTBSCS): {dt_max_ftbscs:.5f} s → {'ESTABLE' if dt <= dt_max_ftbscs else 'INESTABLE'}")

# ========================================================
# ORDEN DE PRECISIÓN DEL ESQUEMA FTCS Y FTBSCS
# ========================================================
print("\n--- Orden de precisión ---")
import numpy as np
import matplotlib.pyplot as plt

# Configuración de estilo
plt.rcParams.update({'font.size': 12, 'font.family': 'serif'})

# ======================================================
# 1. PARÁMETROS OPTIMIZADOS PARA PENDIENTES
# ======================================================
L = 18.0
v = 0.01
D = 0.01
T_final = 360.0  # Un tiempo menor ayuda a que el error no se sature
dt_fijo = 0.001  # dt muy pequeño para no interferir con la pendiente de dx
dx_values = [0.1, 0.05, 0.025, 0.0125] 
# ======================================================
# 2. NORMALIZACIÓN
# ======================================================
x_fine = np.linspace(0, L, 5000)
u_init_fine = np.exp((v * x_fine) / (2 * D)) * np.sin((np.pi * x_fine) / L)
FACTOR_NORM = np.max(np.abs(u_init_fine))
print(f"Factor de Normalización: {FACTOR_NORM:.4f}\n")

# ======================================================
# 3. FUNCIONES
# ======================================================
def condicion_inicial(x):
    val = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    return val / FACTOR_NORM

def solucion_analitica(x, t):
    lambda_val = (v**2) / (4 * D) + (D * np.pi**2) / (L**2)
    term_space = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    term_time = np.exp(-lambda_val * t)
    return (term_space * term_time) / FACTOR_NORM

# ======================================================
# 4. SIMULACIÓN
# ======================================================
linf_ftcs_list = []
linf_ftbs_list = []

for dx in dx_values:
    # --- Configuración ---
    Nx = int(L / dx) + 1
    x = np.linspace(0, L, Nx)
    nt = int(T_final / dt_fijo)
    
    # Coeficientes r y s
    r = (v * dt_fijo) / dx
    s = (D * dt_fijo) / (dx**2)
    
    # Inicialización
    u_ftcs = condicion_inicial(x)
    u_ftbs = condicion_inicial(x)
    u_ftcs[[0, -1]] = 0.0
    u_ftbs[[0, -1]] = 0.0
    
    # Bucle Temporal
    for n in range(nt):
        u_next_ftcs = np.zeros_like(u_ftcs)
        u_next_ftbs = np.zeros_like(u_ftbs)
        
        # FTCS: c_j^{n+1} = (r/2 + s)c_{j-1} + (1 - 2s)c_j + (-r/2 + s)c_{j+1}
        u_next_ftcs[1:-1] = (r/2 + s) * u_ftcs[:-2] + \
                            (1 - 2*s) * u_ftcs[1:-1] + \
                            (-r/2 + s) * u_ftcs[2:]
                            
        # FTBSCS: c_j^{n+1} = (r + s)c_{j-1} + (1 - r - 2s)c_j + s*c_{j+1}
        u_next_ftbs[1:-1] = (r + s) * u_ftbs[:-2] + \
                            (1 - r - 2*s) * u_ftbs[1:-1] + \
                            s * u_ftbs[2:]
        
        u_next_ftcs[[0, -1]] = 0.0; u_next_ftbs[[0, -1]] = 0.0
        u_ftcs[:] = u_next_ftcs[:]
        u_ftbs[:] = u_next_ftbs[:]
    
    # Error L-Infinito
    u_exact = solucion_analitica(x, T_final)
    
    abs_err_ftcs = np.abs(u_ftcs - u_exact)
    abs_err_ftbs = np.abs(u_ftbs - u_exact)
    
    linf_ftcs = np.max(abs_err_ftcs)
    linf_ftbs = np.max(abs_err_ftbs)
    
    linf_ftcs_list.append(linf_ftcs)
    linf_ftbs_list.append(linf_ftbs)
    
    # Índices para graficar puntos
    idx_ftcs = np.argmax(abs_err_ftcs)
    idx_ftbs = np.argmax(abs_err_ftbs)
    print(f"dx = {dx} -> FTCS: {linf_ftcs:.6f} | FTBSCS: {linf_ftbs:.6f}")

# Rango de dx para las líneas de referencia
dx_ref = np.array([0.01, 0.15]) 

# ======================================================
# 6. GRÁFICA DE PRECISIÓN - FTCS
# ======================================================
plt.figure(figsize=(8, 6))

# Graficar los DATOS reales para FTCS
plt.loglog(dx_values, linf_ftcs_list, 'b-o', linewidth=2, markersize=8, label='FTCS')

# Referencia Pendiente 2 (Ecuación: y = C * x^2)
C2 = linf_ftcs_list[-1] / (dx_values[-1]**2) * 0.5 
y_ref2 = C2 * dx_ref**2
plt.loglog(dx_ref, y_ref2, 'k--', linewidth=1.5, alpha=0.7)
plt.text(dx_ref[1], y_ref2[1], r'$O(\Delta x^2)$', fontsize=12, color='black', ha='right', va='bottom')

# Detalles de la gráfica FTCS
plt.xlabel(r'$\Delta x$ (m)', fontsize=12)
plt.ylabel(r'Error $L^\infty$', fontsize=12)
plt.title(r'', fontsize=14)
plt.grid(True, which="both", linestyle='--', alpha=0.5)
plt.legend()
plt.tight_layout()
plt.show()

# ======================================================
# 7. GRÁFICA DE PRECISIÓN - FTBSCS
# ======================================================
plt.figure(figsize=(8, 6))

# Graficar los DATOS reales para FTBSCS
plt.loglog(dx_values, linf_ftbs_list, 'o-', linewidth=2, markersize=8,color='orange', label='FTBSCS')

# Referencia Pendiente 1 (Ecuación: y = C * x^1)
C1 = linf_ftbs_list[-1] / (dx_values[-1]**1) * 0.5
y_ref1 = C1 * dx_ref**1
plt.loglog(dx_ref, y_ref1, 'k--', linewidth=1.5, alpha=0.7)
plt.text(dx_ref[1], y_ref1[1], r'$O(\Delta x)$', fontsize=12, color='black', ha='right', va='bottom')

# Detalles de la gráfica FTBSCS
plt.xlabel(r'$\Delta x$ (m)', fontsize=12)
plt.ylabel(r'Error $L^\infty$', fontsize=12)
plt.title(r'', fontsize=14)
plt.grid(True, which="both", linestyle='--', alpha=0.5)
plt.legend()
plt.tight_layout()
plt.show()

import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({'font.size': 12, 'font.family': 'serif'})

# ======================================================
# 1) PARÁMETROS
# ======================================================
L = 18.0
v = 0.01
D = 0.01
T_final = 360.0

dx = 0.05
dt_values = [0.12, 0.06, 0.03, 0.015]

# ======================================================
# 2) MALLA ESPACIAL + NORMALIZACIÓN
# ======================================================
Nx = int(L / dx) + 1
x = np.linspace(0, L, Nx)

x_fine = np.linspace(0, L, 5000)
u_init_fine = np.exp((v * x_fine) / (2 * D)) * np.sin((np.pi * x_fine) / L)
FACTOR_NORM = np.max(np.abs(u_init_fine))

def condicion_inicial(x):
    val = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    return val / FACTOR_NORM

# ======================================================
# 3) SIMULACIÓN
# ======================================================
def run_schemes(dt0):
    nt = int(round(T_final / dt0))
    nt = max(nt, 1)
    dt = T_final / nt 

    r = (v * dt) / dx
    s = (D * dt) / (dx**2)

    u_ftcs = condicion_inicial(x).copy()
    u_ftbscs = condicion_inicial(x).copy()
    
    u_next_ftcs = np.zeros_like(u_ftcs)
    u_next_ftbscs = np.zeros_like(u_ftbscs)

    for _ in range(nt):
        # FTCS
        u_next_ftcs[1:-1] = (r/2 + s) * u_ftcs[:-2] + \
                            (1 - 2*s) * u_ftcs[1:-1] + \
                            (-r/2 + s) * u_ftcs[2:]
        # FTBSCS
        u_next_ftbscs[1:-1] = (r + s) * u_ftbscs[:-2] + \
                              (1 - r - 2*s) * u_ftbscs[1:-1] + \
                              s * u_ftbscs[2:]

        u_ftcs[:] = u_next_ftcs
        u_ftbscs[:] = u_next_ftbscs

    return dt, u_ftcs, u_ftbscs

# ======================================================
# 4) CÁLCULO DE ERRORES
# ======================================================
dt_ref0 = min(dt_values) / 64.0
dt_ref, u_ref_ftcs, u_ref_ftbscs = run_schemes(dt_ref0)

dt_used, Et_ftcs, Et_ftbscs = [], [], []

for dt0 in dt_values:
    dt, u_f, u_b = run_schemes(dt0)
    dt_used.append(dt)
    Et_ftcs.append(np.max(np.abs(u_f - u_ref_ftcs)))
    Et_ftbscs.append(np.max(np.abs(u_b - u_ref_ftbscs)))

dt_used = np.array(dt_used)
Et_ftcs = np.array(Et_ftcs)
Et_ftbscs = np.array(Et_ftbscs)

# Línea de referencia O(dt)
dt_line = np.array([dt_used.min(), dt_used.max()])

# ======================================================
# 5) GRÁFICAS
# ======================================================

# --- FIGURA 1: ERROR FTCS ---
plt.figure(figsize=(8, 6))
plt.loglog(dt_used, Et_ftcs, 'bo-', linewidth=2, label=r'FTCS')
C1 = Et_ftcs[-1] / dt_used[-1] # Ajuste al último punto
plt.loglog(dt_line, C1 * dt_line, 'k--', label=r'Ref. $O(\Delta t)$')
plt.title('', fontsize=14)
plt.xlabel(r'$\Delta t$ (s)', fontsize=12)
plt.ylabel('Error $L^\infty$', fontsize=12)
plt.grid(True, which="both", linestyle='--', alpha=0.6)
plt.legend()
plt.tight_layout()

# --- FIGURA 2: ERROR FTBSCS ---
plt.figure(figsize=(8, 6))
plt.loglog(dt_used, Et_ftbscs, 'o-', linewidth=2, color='orange', label=r'FTBSCS')
C2 = Et_ftbscs[-1] / dt_used[-1]
plt.loglog(dt_line, C2 * dt_line, 'k--', label=r'Ref. $O(\Delta t)$')
plt.title('', fontsize=14)
plt.xlabel(r'$\Delta t$ (s)', fontsize=12)
plt.ylabel('Error $L^\infty$', fontsize=12)
plt.grid(True, which="both", linestyle='--', alpha=0.6)
plt.legend()
plt.tight_layout()

plt.show()


# ========================================================
# ERROR DE TRUNCAMIENTO TOTAL DEL ESQUEMA FTCS Y FTBSCS
# ========================================================
print("\n--- Error de Truncamiento total ---")
import numpy as np
import matplotlib.pyplot as plt

# ======================================================
# 1. PARÁMETROS FÍSICOS Y CONFIGURACIÓN
# ======================================================
L, v, D, T_final = 18.0, 0.01, 0.01, 100.0
plt.rcParams.update({'font.size': 11, 'font.family': 'serif'})

# Factor de normalización basado en la condición inicial
def obtener_factor_norm():
    x_f = np.linspace(0, L, 1000)
    u = np.exp((v * x_f) / (2 * D)) * np.sin((np.pi * x_f) / L)
    return np.max(np.abs(u))

FACTOR_NORM = obtener_factor_norm()

def condicion_inicial(x):
    return (np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)) / FACTOR_NORM

def solucion_analitica(x, t):
    lambda_val = (v**2) / (4 * D) + (D * np.pi**2) / (L**2)
    term_space = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    term_time = np.exp(-lambda_val * t)
    return (term_space * term_time) / FACTOR_NORM

# ======================================================
# 2. ESQUEMA FTCS
# ======================================================
def calcular_error_ftcs(dx, dt):
    Nx = int(L / dx) + 1
    x = np.linspace(0, L, Nx)
    nt = int(T_final / dt)
    
    r, s = (v * dt) / dx, (D * dt) / (dx**2)
    
    # Condición de estabilidad (CFL para Difusión)
    if s > 0.5:
        return None # Indica inestabilidad
        
    u = condicion_inicial(x)
    for _ in range(nt):
        un = u.copy()
        u[1:-1] = (r/2 + s)*un[:-2] + (1 - 2*s)*un[1:-1] + (-r/2 + s)*un[2:]
        u[[0, -1]] = 0.0 # Condiciones de frontera
        
    u_exact = solucion_analitica(x, T_final)
    return np.max(np.abs(u - u_exact))

# ======================================================
# 3. CÁLCULO DEL ERROR TOTAL (Variando ambos pasos)
# ======================================================
# Nota: Reducimos dt más rápido que dx para ver la convergencia O(dx^2)
dx_vals = np.array([0.2, 0.1, 0.05, 0.025])
dt_vals = dx_vals**2 * 0.5 # Mantenemos s constante y bajo para estabilidad
errores = []

for dx, dt in zip(dx_vals, dt_vals):
    err = calcular_error_ftcs(dx, dt)
    errores.append(err)
    print(f"dx: {dx:.4f} | dt: {dt:.6f} | Error L-inf: {err:.2e}")

# ======================================================
# 4. GRÁFICA DE TRUNCAMIENTO TOTAL
# ======================================================
plt.figure(figsize=(8, 6))
plt.loglog(dx_vals, errores, 'b-o', linewidth=2, markersize=8, label='FTCS')

# Línea de referencia O(dx^2)
C = errores[-1] / (dx_vals[-1]**2)
plt.loglog(dx_vals, C * dx_vals**2, 'k--', alpha=0.7, label='Ref. $O(\Delta x^2)$')

plt.title('', fontsize=13)
plt.xlabel(r'$\Delta x$ (m)')
plt.ylabel(r'Error $L^\infty$')
plt.grid(True, which="both", linestyle='--', alpha=0.5)
plt.legend()
plt.tight_layout()
plt.show()

import numpy as np
import matplotlib.pyplot as plt

# ======================================================
# 1. PARÁMETROS FÍSICOS Y CONFIGURACIÓN
# ======================================================
L, v, D, T_final = 18.0, 0.01, 0.01, 100.0
plt.rcParams.update({'font.size': 11, 'font.family': 'serif'})

def obtener_factor_norm():
    x_f = np.linspace(0, L, 1000)
    u = np.exp((v * x_f) / (2 * D)) * np.sin((np.pi * x_f) / L)
    return np.max(np.abs(u))

FACTOR_NORM = obtener_factor_norm()

def condicion_inicial(x):
    return (np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)) / FACTOR_NORM

def solucion_analitica(x, t):
    lambda_val = (v**2) / (4 * D) + (D * np.pi**2) / (L**2)
    term_space = np.exp((v * x) / (2 * D)) * np.sin((np.pi * x) / L)
    term_time = np.exp(-lambda_val * t)
    return (term_space * term_time) / FACTOR_NORM

# ======================================================
# 2. ESQUEMA FTBSCS
# ======================================================
def calcular_error_ftbscs(dx, dt):
    Nx = int(L / dx) + 1
    x = np.linspace(0, L, Nx)
    nt = int(round(T_final / dt))
    dt_real = T_final / nt # Ajuste para que el tiempo final sea exacto
    
    r, s = (v * dt_real) / dx, (D * dt_real) / (dx**2)
    
    # Condición de estabilidad heurística para FTBSCS
    if (r + 2*s) > 1.0:
        return None
        
    u = condicion_inicial(x)
    for _ in range(nt):
        un = u.copy()
        # FTBSCS: Backward space para la advección
        u[1:-1] = (r + s)*un[:-2] + (1 - r - 2*s)*un[1:-1] + s*un[2:]
        u[[0, -1]] = 0.0
        
    u_exact = solucion_analitica(x, T_final)
    return np.max(np.abs(u - u_exact))

# ======================================================
# 3. CÁLCULO DEL ERROR TOTAL (Refinamiento lineal)
# ======================================================
# En FTBSCS, como ambos son O(h), refinamos dx y dt linealmente
dx_vals = np.array([0.1, 0.05, 0.025, 0.0125])
dt_vals = dx_vals * 0.1 # Relación lineal para observar O(h) total
errores = []

print(f"{'dx':<10} | {'dt':<10} | {'Error L-inf':<12}")
print("-" * 40)

for dx, dt in zip(dx_vals, dt_vals):
    err = calcular_error_ftbscs(dx, dt)
    if err is not None:
        errores.append(err)
        print(f"{dx:<10.4f} | {dt:<10.6f} | {err:.2e}")

# ======================================================
# 4. GRÁFICA DE TRUNCAMIENTO TOTAL
# ======================================================
plt.figure(figsize=(8, 6))
plt.loglog(dx_vals[:len(errores)], errores, 'o-', color='orange', linewidth=2, markersize=8, label='FTBSCS')

# Línea de referencia O(dx) - Primer Orden
C = errores[-1] / (dx_vals[len(errores)-1])
plt.loglog(dx_vals, C * dx_vals, 'k--', alpha=0.7, label='Ref. $O(\Delta x)$')

plt.title('', fontsize=13)
plt.xlabel(r'$\Delta x$ (m)')
plt.ylabel(r'Error $L^\infty$')
plt.grid(True, which="both", linestyle='--', alpha=0.5)
plt.legend()
plt.tight_layout()
plt.show()
