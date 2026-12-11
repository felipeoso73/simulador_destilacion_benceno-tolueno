
# Simulador de Columna de Destilación Binaria (Benceno–Tolueno)

Simulador en **MATLAB / GNU Octave** para el análisis de una columna de destilación binaria continua del sistema **Benceno–Tolueno** (Benceno como componente ligero/clave), incorporando **eficiencia de etapa de Murphree en fase vapor (η<sub>M</sub>)**, estimación del reflujo mínimo (R<sub>min</sub>), simulación etapa por etapa y **análisis de sensibilidad energética del rehervidor (Q<sub>R</sub> frente a R/R<sub>min</sub>)**.

## Características principales

- **Modelo de equilibrio líquido–vapor (VLE):** Relación de volatilidad relativa constante (&alpha; = 2.48) para el par Benceno–Tolueno.
- **Reflujo mínimo y operación:** Cálculo de R<sub>min</sub> a partir de la intersección de la *q*-línea con la curva de equilibrio y evaluación a un múltiplo operativo configurable (R/R<sub>min</sub> = 1.35).
- **Eficiencia de Murphree en vapor:** Corrección del enriquecimiento real por etapa mediante &eta;<sub>M</sub> = (y<sub>out</sub> - y<sub>in</sub>) / (y<sub>eq</sub> - y<sub>in</sub>), con seguimiento de zonas de enriquecimiento y agotamiento.
- **Sensibilidad energética:** Barrido de R / R<sub>min</sub> (de 1.05 a 2.50) para cuantificar el impacto en el vapor generado en el fondo y la carga térmica del rehervidor (Q<sub>R</sub> en kW).
- **Visualización de 2 paneles:**
  1. Diagrama *x–y* con curva de equilibrio, diagonal *y = x*, líneas de operación y escalones con eficiencia de Murphree.
  2. Curva de sensibilidad energética Q<sub>R</sub> vs. R / R<sub>min</sub> con el punto operativo actual destacado.

## Parámetros base configurados

| Parámetro | Símbolo | Valor base | Unidad |
| :--- | :---: | :---: | :---: |
| Flujo de alimentación | F | 100.0 | kmol/h |
| Composición de alimentación (Benceno) | z<sub>F</sub> | 0.45 | fracción molar |
| Condición térmica de alimentación | *q* | 1.0 | líquido saturado |
| Composición en destilado | x<sub>D</sub> | 0.96 | fracción molar |
| Composición en fondos | x<sub>B</sub> | 0.03 | fracción molar |
| Volatilidad relativa | &alpha; | 2.48 | adimensional |
| Eficiencia de Murphree (vapor) | &eta;<sub>M</sub> | 0.80 | adimensional |
| Múltiplo de reflujo operativo | R / R<sub>min</sub> | 1.35 | adimensional |
| Calor latente de vaporización | &lambda;<sub>vap</sub> | 30700 | kJ/kmol |

## Ejecución

1. Guarda el script principal como `simulador_destilacao_bt.m`.
2. Ábrelo en **MATLAB** o **GNU Octave** y ejecútalo desde la consola o con `F5`:
   ```matlab
   simulador_destilacion_bt
