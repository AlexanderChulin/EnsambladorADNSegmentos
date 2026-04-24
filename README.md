# Procesador de Secuencias de ADN en Ensamblador x86-64

Este proyecto procesa un archivo FASTA de ADN (por defecto `E.COLI.FNA`) y realiza un flujo completo de análisis:

1. Lee y analiza el header del FASTA.
2. Solicita un tamano de palabra (`wordSize`).
3. Genera segmentos con ventana deslizante.
4. Ordena segmentos por orden ASCII.
5. Escribe segmentos en `segmentos_ordenados.txt`.
6. Cuenta repeticiones de segmentos y guarda resultados en `conteo_segmentos.txt`.
7. Muestra en terminal el total de segmentos generados y el conteo por segmento.

## Estructura del proyecto

- `dna_Processor.asm`: version optimizada.
- `dna_Processor_sin_optimizar.asm`: version base/sin optimizaciones.
- `E.COLI.FNA`: archivo de entrada FASTA.
- `segmentos_ordenados.txt`: salida con segmentos ordenados.
- `conteo_segmentos.txt`: salida con conteo de repeticiones.

## Requisitos

- Linux x86-64
- `yasm` (ensamblador)
- `ld` (enlazador GNU)

Comprobar herramientas:

```bash
yasm --version
ld --version
```

## Compilar y ejecutar

### Opcion 1: Version optimizada (`dna_Processor.asm`)

```bash
cd /home/gretel/Ensamblador
yasm -f elf64 dna_Processor.asm -o dna_Processor.o
ld dna_Processor.o -o dna_Processor
./dna_Processor
```

### Opcion 2: Version sin optimizar (`dna_Processor_sin_optimizar.asm`)

```bash
cd /home/gretel/Ensamblador
yasm -f elf64 dna_Processor_sin_optimizar.asm -o dna_Processor_sin_optimizar.o
ld dna_Processor_sin_optimizar.o -o dna_Processor_sin_optimizar
./dna_Processor_sin_optimizar
```

## Entrada del programa

Cuando ejecutes el binario, el programa pedira:

- Tamano de palabra entre `1` y `20`.

Ejemplo:

```text
Ingrese el tamano de palabra (1-20): 5
```

## Salidas generadas

### 1) `segmentos_ordenados.txt`

Contiene un segmento por linea, con caracteres separados por comas.

Ejemplo:

```text
A,A,A,A,A
A,A,A,A,C
A,A,A,A,G
```

### 2) `conteo_segmentos.txt`

Contiene cada segmento distinto y su frecuencia:

```text
A,A,A,A,A -> 5
A,A,A,A,C -> 2
A,A,A,A,G -> 1
```

## Flujo resumido

- Lectura y validacion de secuencias de ADN (`A`, `C`, `G`, `T`).
- Generacion de segmentos por ventana deslizante.
- Ordenamiento para agrupar iguales.
- Conteo de segmentos repetidos.
- Escritura de resultados en archivos y despliegue en terminal.

## Solucion de problemas

### Error: invalid effective address

Suele aparecer por direccionamiento no valido (por ejemplo, suma de tres registros en memoria).

### Error: no se puede encontrar .o

Significa que el ensamblado fallo antes del enlazado. Revisa primero los errores de `yasm`.

### No se generan segmentos

Verifica:

1. Que el archivo `E.COLI.FNA` exista en la carpeta del proyecto.
2. Que el `wordSize` este entre 1 y 20.
3. Que el archivo FASTA contenga secuencias validas (`A/C/G/T` en mayusculas).

## Notas de rendimiento

- La version optimizada esta pensada para procesar volumenes grandes.
- Si el tiempo de ejecucion sube por tamano de archivo, considera usar la version optimizada y monitorear memoria disponible.

## Licencia

Uso academico/educativo (ajustable segun tus necesidades).