# Resitencia a insecticidas



Aplicación web en **R Shiny** para detectar a partir de un archivo de variantes genomicas en formato **GDS** (SeqArray), la presencia o ausencia de SNP asociados a resistencia a insecticidas en *Anopheles* .


La aplicación:

- Filtra un archivo `.gds` usando las posiciones de `DataBase.csv`.
- Interpreta el genotipo de cada muestra como **Ausente**, **Heterocigoto**, **Homocigoto resistente** u **Otro alelo**.
- Muestra un **reporte web** con los resultados.
- Es posible descargar el reporte en formato **pdf**

 ## Requisitos 
- R \>= 4.5 (probado con R 4.6.0)
- Paquetes de R:
  - `shiny`
  - `dplyr`
  - `SeqArray` (Bioconductor)


## Instrucciones para su uso en local

1. Debe descargar los archivos y almacenarlos en la misma carpeta
2. Debe abrir `app.R`  en Rstudio y presionar **Run App**. Se abrira en su navegador por defecto la app.
3. Seleccione el archivo de variantes genomicas en formato `.gds` , inmediatamente empezara la carga del archivo.  
    **Nota** En caso de tener un archivo `.vcf` lo puede convertir usando la función de la libreria `SeqArray` `seqVCF2GDS()`.  Los argumentos de la funcion son: 1. el archivo que se desea convertir y 2. el archivo al que se desea convertir. Ejemplo `seqVCF2GDS("archivo_entrada.vcf.gz", "archivo_salida.gds")`
4. Con el archivo cargado se  presiona «Analizar».
5. Podra ver el reporte web en pantalla
6.  Si lo desea podra descargar un reporte PDF al presionar «Descargar reporte (PDF)»



### `DataBase.csv`

Base de datos de SNP asociados a resistencia. Debe contener las siguientes columnas en un archivo `.csv`:

| Columna            | Descripción                   | Ejemplo           |
|--------------------|-------------------------------|-------------------|
| `gen`              | Gen afectado                  | `Vgsc`            |
| `mutacion`         | Nombre de la mutación         | `L995F`           |
| `cromosoma`        | Cromosoma                     | `2L`              |
| `posicion`         | Posición genómica             | `2422652`         |
| `ref`              | Alelo de referencia           | `A`               |
| `alt`              | Alelo de resistencia          | `T`               |
| `Tipo_Insecticida` | Grupo de insecticida asociado | `Piretroide/ DDT` |

Ejemplo:

``` csv
gen,mutacion,cromosoma,posicion,ref,alt,Tipo_Insecticida
Vgsc,L995F,2L,2422652,A,T,Piretroide/ DDT
Ace1,G119S,2R,3492074,G,A,Organofosforados/Carbamatos
Rdl,A296G,2L,25429236,C,G,Organoclorados
```

## Interpretación de resultados

| Estado | Significado | Alelo de resistencia |
|------------------------|------------------------|------------------------|
| **Ausente** | El genotipo coincide con el alelo de referencia | Ausente |
| **Heterocigoto** | El genotipo presenta una copia del alelo de resistencia | Presente |
| **Homocigoto resistente** | El genotipo presenta dos copias del alelo de resistencia | Presente |
| **Otro alelo** | El genotipo no coincide con `ref` ni `alt` | No evaluable |
| **No detectado en el archivo** | La posición evaluada no está presente en el GDS | No evaluable |
| **Sin genotipo** | La posición está en el GDS pero no tiene genotipo asignado | No evaluable |

## Estructura del proyecto

``` text
Insecticida/
├── app.R           # Interfaz y servidor Shiny (botones, carga, descarga)
├── funciones.R     # Análisis con SeqArray y generación de reportes PDF/HTML
├── DataBase.csv    # Base de datos de SNP asociados a resistencia
├── manifest.json   # Manifiesto de despliegue (Posit Connect Cloud)
├── .gitignore      # Excluye *.gds, *.vcf, .RData, .Rhistory, etc.
└── README.md
```

## Cómo funciona

1.  `app.R` lee `DataBase.csv` y lo valida.
2.  Al pulsar **Analizar**, `analizar_gds()` abre el GDS con `seqOpen()`, filtra las posiciones con `seqSetFilterPos()`, extrae genotipos con `seqApply()` / `seqGetData()` y cierra el archivo con `seqClose()`.
3.  Cada genotipo se traduce a nucleótidos y se clasifica según `ref` y `alt`.
4.  El resultado se muestra con `generar_html_reporte()` y se exporta con `generar_reporte_pdf()`.


## Version web
Existe una version en <https://resistencia-insecticida.share.connect.posit.cloud>  
**Nota**: Dadas la limitaciones del alojamiento gratuito de Posit Cloud, la carga de archivos GDS de gran tamaño puede tomar varios minutos. Se debe esperar hasta que finalice la barra de progreso antes de pulsar «Analizar»  
Por este motivo se  recomienda ejecutar en local

## Notas y limitaciones

- La aplicación está pensada para fines de investigación y docencia; no es una herramienta de diagnóstico.
- El análisis se hace por posición
- Archivos GDS muy grandes pueden tardar **varios minutos** en subirse (por ejemplo, un archivo de \~1 GB). El límite de carga está configurado en 2 GB, pero Posit Connect Cloud y otros servicios pueden imponer límites o tiempos de espera menores; si la carga falla, ejecuta la app localmente con `shiny::runApp(".")`.
- Si una posición de `DataBase.csv` no existe en el GDS, se reporta como **No detectado en el archivo**.

## Autor

Frank Melo — [GitHub](https://github.com/Frank-Melo)







