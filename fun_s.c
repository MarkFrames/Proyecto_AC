/*  Arquitectura de Computadores - Ingenier�a Inform�tica (Facultad de Inform�tica - EHU)
    Laboratorio de OpenMP - PROYECTO

    fun_s.c        VERSI�N SECUENCIAL
    Rutinas utilizadas en el programa grupopal.c
*****************************************************************************************/

#include <stdlib.h>
#include <math.h>
#include <float.h>      // DBL_MAX
#include <string.h>
#include <omp.h>

#include "def_gp.h"   // definiciones de constantes y estructuras de datos


/* 1 - Funci�n para calcular la distancia entre dos palabras
       (distancia del coseno)

       Entrada:  dos palabras de la variable DIMENSIONES (por referencia)
       Salida:   distancia (double)
******************************************************************************************/
double dist_pal(float *pal1, float *pal2){
    // POR HACER
    // Calcular la distancia entre dos elementos (distancia de correlaci�n)
    int i = 0; 
    double mediaX = 0.0, mediaY = 0.0, distX = 0.0, distY = 0.0, num = 0.0, denX = 0.0, denY = 0.0;
    double pearson, pearson_correlation, correlation_distance;

    for (i = 0; i < DIMENSIONES; i++) { //"#define DIMENSIONES 50", por lo que con un for se puede hacer
        mediaX += pal1[i];
        mediaY += pal2[i];
    }
    mediaX = mediaX / DIMENSIONES;
    mediaY = mediaY / DIMENSIONES;

    for (i = 0; i < DIMENSIONES; i++) {
        distX = pal1[i] - mediaX; //xi-mediaX
        distY = pal2[i] - mediaY; //yi-mediaY

        num  += distX * distY; //numerador
        denX += distX * distX; //denominadorX
        denY += distY * distY; //denominadorY
    }
    if (denX == 0.0 || denY == 0.0) return 0.5;

    pearson = num/(sqrt(denX)*sqrt(denY));
    pearson_correlation = (pearson + 1.0)/2.0; //rango 0-1
    correlation_distance = 1.0 - pearson_correlation; //calcular distancia

    return correlation_distance;
}


/* 2 - Funci�n para calcular el grupo m�s cercano (centroide m�s cercano)

       Entrada:  num_pal  n�mero de palabras, int
                 pal     matriz de tama�o EMAX x DIMENSIONES
                 cent     matriz de tama�o num_clusters x DIMENSIONES
       Salida:   grupo   vector de tama�o EMAX, con el grupo correspondiente a cada palabra
******************************************************************************************/
void grupo_cercano (int num_pal, float pal[][DIMENSIONES], float cent[][DIMENSIONES], int *grupo){
    // POR HACER
    // grupo: centroide m�s cercano a cada elemento; ese elemento es su �grupo�
    int i, j, mejor_grupo;
    double dist, min_dist;

    for (i = 0; i < num_pal; i++) {
        min_dist = dist_pal(pal[i], cent[0]); //minimo provisional
        mejor_grupo = 0; //inicializo a 0 por cada i

        for (j = 1; j < num_clusters; j++) {
            dist = dist_pal(pal[i], cent[j]); //dist actual
            if (dist < min_dist) {
                min_dist = dist;
                mejor_grupo = j; //asigno el mejor de j
            }
        }
        grupo[i] = mejor_grupo; //asigno el mejor de los mejores
    }
}


/* 3 - Validaci�n de la clasificaci�n: compacidad de los grupos y de los centroides
       Se calcula el �ndice CVI

       Entrada:  pal     palabras del archivo (matriz de tama�o EMAX x DIMENSIONES)
                 grupos   lista de miembros de los grupos (vector de structs de tama�o num_clusters: palabras y cantidad)
                 cent     centroides de los grupos (num_clusters x DIMENSIONES)
       Salida:   �ndice CVI
                 compacidad    compacidad de los grupos
******************************************************************************************/
double validacion (float pal[][DIMENSIONES], struct cluster *grupos, float cent[][DIMENSIONES], float *compacidad){
  // POR HACER
  // Calcular la compacidad de los grupos: la distancia m�xima entre sus miembros
  // Calcular la dispersi�n de los grupos: para todos los elementos de cada grupo, calcular la distancia m�nima a los centroides de los dem�s grupos y, despu�s, el m�nimo de esas distancias.
  // Calcular el �ndice CVI

    int g, a, b, c;
    int idx_a, idx_b;
    double d, max_comp_grupo, min_sep, max_comp_global;

    min_sep = DBL_MAX; //minima distancia (double max)
    max_comp_global = 0.0; //maxima compacidad

    //recorre cada grupo(g) y compara todas las parejas distintas de palabras dentro de el (a y b), para quedarse con la distancia maxima
    for (g = 0; g < num_clusters; g++) {
        max_comp_grupo = 0.0; //inicializo compacidad del grupo g a 0
        for (a = 0; a < grupos[g].num; a++) {
            idx_a = grupos[g].elem[a]; //indice real de la palabra a en pal
            for (b = a + 1; b < grupos[g].num; b++) {
                idx_b = grupos[g].elem[b]; //indice real de la palabra b en pal (que es distinta de a y sin repetir pareja)
                d = dist_pal(pal[idx_a], pal[idx_b]); //distancia entre miembros del mismo grupo
                if (d > max_comp_grupo) {
                    max_comp_grupo = d; //actualizo distancia maxima
                }
            }

            // recorre cada grupo(g) para quedarse con la distancia minima global
            for (c = 0; c < num_clusters; c++) {
                if (c != g) { //evito compararlo con su mismo grupo(g)
                    d = dist_pal(pal[idx_a], cent[c]); //distancia palabra a centroide de otro grupo
                    if (d < min_sep) {
                        min_sep = d; //minimo global de las distancias
                    }
                }
            }
        }

        compacidad[g] = (float)max_comp_grupo;
        if (max_comp_grupo > max_comp_global) {
            max_comp_global = max_comp_grupo;
        }
    }

    if (max_comp_global == 0.0) {
        return 0.0;
    }
    return min_sep / max_comp_global; //indice CVI (separacion minima / compacidad maxima)
}

/* 4 - Funci�n para analizar las areas

       Entrada:  grupos   lista de miembros de los grupos (vector de structs de tama�o num_clusters: palabras y cantidad)
                 area     informaci�n sobre las areas (EMAX x TEMAS)
       Salida:   dist_area an�lisis de las areas: medianas m�ximas y m�nimas, y sus grupos
******************************************************************************************/

int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a;
    float fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}
void analizar_areas (struct cluster *grupos, float area[][TEMAS], struct analisis *dist_area){
  // POR HACER
  // Procesar la informaci�n de las areas UNESCO entre los miembros de cada grupo:
  //   Mediana de las medidas de pertenencia a cada �rea UNESCO.
  //   Para cada c�digo UNESCO, encontrar las medianas m�xima y m�nima, e identificar el grupo correspondiente.
    
    int t, k, i;

    for (t = 0; t < TEMAS; t++) {
        float max_val = -1.0f;
        float min_val = 2.0f;
        int max_grupo = -1;
        int min_grupo = -1;

        for (k = 0; k < num_clusters; k++) {
            int n_elem = grupos[k].num;
            if (n_elem == 0) continue; // Evitar grupos vacíos

            float *valores = (float *)malloc(n_elem * sizeof(float));

            // Extraer los valores del tema 't' para todas las palabras del grupo 'k'
            for (i = 0; i < n_elem; i++) {
                int idx_palabra = grupos[k].elem[i];
                valores[i] = area[idx_palabra][t];
            }

            // Ordenar los valores de menor a mayor
            qsort(valores, n_elem, sizeof(float), cmp_float);

            // Calcular la mediana según la especificación del enunciado (posición n_elem / 2)
            float mediana = valores[n_elem / 2];
            free(valores);

            // Actualizar máximo y mínimo para el área 't'
            if (mediana > max_val) {
                max_val = mediana;
                max_grupo = k;
            }
            if (mediana < min_val) {
                min_val = mediana;
                min_grupo = k;
            }
        }

        // Guardar resultados en la estructura de salida
        dist_area[t].mmax = max_val;
        dist_area[t].grupo_max = max_grupo;
        dist_area[t].mmin = min_val;
        dist_area[t].grupo_min = min_grupo;
    }
}


// OTRAS FUNCIONES DEL PROGRAMA PRINCIPAL
// ======================================

/* 5 - Calcular los medoides
**************************************************************/

void guardar_ordenado(struct medoide *medoid, int n, double dist, int pos){
    int i, j;
    for(i=0; i<n; i++){
        if(dist < medoid[i].dist){
            for(j=n-2; j>=i; j--){
                medoid[j+1].dist = medoid[j].dist;
                medoid[j+1].pos = medoid[j].pos;
            }
            medoid[i].dist = dist;
            medoid[i].pos = pos;
            break;
        }
    }
}

void calcular_medoides(float pal[][DIMENSIONES], struct cluster *grupos, struct medoide **medoides){
    int     i, j, k;
    int     tam_grupo, elem1, elem2;
    double  dist, dist_min;
    int     pos_min;

    // Inicializar la estructura
    for(i=0; i<num_clusters; i++){
        for(j=0; j<MEDKNN; j++){
            medoides[i][j].dist = DBL_MAX;
            medoides[i][j].pos = -1;
        }
    }

    // Calcular los medoides y sus vecinos
    for(i=0; i<num_clusters; i++){
        // Calcular el medoide
        tam_grupo = grupos[i].num;
        dist_min = DBL_MAX;
        pos_min = -1;
        for(j=0; j<tam_grupo; j++){
            elem1 = grupos[i].elem[j];
            dist = 0.0;
            for(k=0; k<tam_grupo; k++){
                elem2 = grupos[i].elem[k];
                dist += dist_pal(pal[elem1], pal[elem2]);
            }
            if(dist < dist_min){
                dist_min = dist;
                pos_min = elem1;
            }
        }
        if(pos_min!=-1){
            medoides[i][0].dist = 0.0;
            medoides[i][0].pos = pos_min;
        }

        // Buscar los vecinos del medoide
        for(j=0; j<grupos[i].num; j++){
            elem2 = grupos[i].elem[j];
            if(elem2!=pos_min){
                dist = dist_pal(pal[pos_min], pal[elem2]);
                guardar_ordenado(medoides[i]+1, MEDKNN-1, dist, elem2);
            }
        }
    }
}


/* 6 - Valores iniciales de los centroides
**************************************************************/
void inicializar_centroides (float cent[][DIMENSIONES])
{
  int  i, j;
  float rnd;
  srand (13);
  for (i=0; i<num_clusters; i++)
  for (j=0; j<DIMENSIONES/2; j++){
    rnd = ((rand() % 10000) / 10000.0)*8-4;
    cent[i][j] = rnd;
    cent[i][j+DIMENSIONES/2] = rnd;
  }
}



/* 7 - Calcular los nuevos centroides y decidir si se debe terminar o no
**************************************************************/

int calc_centroides (float pal[][DIMENSIONES], float cent[][DIMENSIONES], int *grupo, int num_pal)
{
    int     i, j, fin;
    float   nuevo_cent[num_clusters][DIMENSIONES];
    double  dis_cent;
    double  sumas[num_clusters][DIMENSIONES+1];

    fin = 1;     // 1: la simulaci�n ha terminado; 0: hay que continuar

    // Nuevos centroides: medias de las variables de cada dimensi�n de los miembros
    // grupo: grupo al que pertenece cada palabra
    // sumas: suma de los valores de las variables de los miembros de cada grupo; el �ltimo elemento guarda la cantidad

    for (i=0; i<num_clusters; i++)
    for (j=0; j<DIMENSIONES+1; j++)
      sumas[i][j] = 0.0;

    // Se procesan muchas palabras en paralelo, aunque la mayor parte del c�lculo
    // se realiza en una variable de reducci�n.
    for (i=0; i<num_pal; i++){
      for (j=0; j<DIMENSIONES; j++)
        sumas[grupo[i]][j] += pal[i][j];  // sumar los valores de los miembros de cada grupo para cada variable

      sumas[grupo[i]][DIMENSIONES] ++;         // el �ltimo elemento (DIMENSIONES) guarda la cantidad
    }

    // Calcular los nuevos centroides de los grupos y decidir si se debe terminar (DELTA1)
    for (i=0; i<num_clusters; i++)
    {
      if (sumas[i][DIMENSIONES] > 0)        // el grupo no est� vac�o
      {
        // �Coordenadas� de los nuevos centroides: medias de los miembros
        for (j=0; j<DIMENSIONES; j++)
          nuevo_cent[i][j] = sumas[i][j] / sumas[i][DIMENSIONES];

        // Decidir si se debe terminar
        dis_cent = dist_pal (&nuevo_cent[i][0], &cent[i][0]);
        if (dis_cent > DELTA1)  fin = 0; // el centroide del grupo se ha movido m�s que DELTA1; continuar la simulaci�n

        // Copiar el nuevo centroide
        for (j=0; j<DIMENSIONES; j++)
          cent[i][j] = nuevo_cent[i][j];
      }
    }

    return (fin);
}


/* 8 - Guardar los c�digos UNESCO y sus n�meros de l�nea para imprimirlos despu�s
**************************************************************/
void inicializar_codigos_unesco(struct unesco cod_unesco[]){
  cod_unesco[0].linea = 8015;
  strcpy(cod_unesco[0].nombre, "logic");
  cod_unesco[1].linea = 6934;
  strcpy(cod_unesco[1].nombre, "mathematics");
  cod_unesco[2].linea = 14452;
  strcpy(cod_unesco[2].nombre, "astronomy");
  cod_unesco[3].linea = 5913;
  strcpy(cod_unesco[3].nombre, "physics");
  cod_unesco[4].linea = 6298;
  strcpy(cod_unesco[4].nombre, "chemistry");
  cod_unesco[5].linea = 210;
  strcpy(cod_unesco[5].nombre, "life");
  cod_unesco[6].linea = 1896;
  strcpy(cod_unesco[6].nombre, "earth");
  cod_unesco[7].linea = 2277;
  strcpy(cod_unesco[7].nombre, "agriculture");
  cod_unesco[8].linea = 743;
  strcpy(cod_unesco[8].nombre, "medical");
  cod_unesco[9].linea = 766;
  strcpy(cod_unesco[9].nombre, "technology");
  cod_unesco[10].linea = 14797;
  strcpy(cod_unesco[10].nombre, "anthropology");
  cod_unesco[11].linea = 6288;
  strcpy(cod_unesco[11].nombre, "demographics");
  cod_unesco[12].linea = 259;
  strcpy(cod_unesco[12].nombre, "economic");
  cod_unesco[13].linea = 4461;
  strcpy(cod_unesco[13].nombre, "geography");
  cod_unesco[14].linea = 312;
  strcpy(cod_unesco[14].nombre, "history");
  cod_unesco[15].linea = 3737;
  strcpy(cod_unesco[15].nombre, "judicial");
  cod_unesco[16].linea = 19675;
  strcpy(cod_unesco[16].nombre, "linguistics");
  cod_unesco[17].linea = 37538;
  strcpy(cod_unesco[17].nombre, "pedagogy");
  cod_unesco[18].linea = 215;
  strcpy(cod_unesco[18].nombre, "politic");
  cod_unesco[19].linea = 6991;
  strcpy(cod_unesco[19].nombre, "psychology");
  cod_unesco[20].linea = 731;
  strcpy(cod_unesco[20].nombre, "art");
  cod_unesco[21].linea = 12425;
  strcpy(cod_unesco[21].nombre, "sociology");
  cod_unesco[22].linea = 5424;
  strcpy(cod_unesco[22].nombre, "ethics");
  cod_unesco[23].linea = 4268;
  strcpy(cod_unesco[23].nombre, "philosophy");
}
