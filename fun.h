/*  Arquitectura de Computadores - Ingeniería Informática (Facultad de Informática - EHU)
    Laboratorio de OpenMP - PROYECTO

    fun.h
    Prototipos de las funciones utilizadas en los archivos grupopal_s.c y fun_s.c
*******************************************************************/

#ifndef FUN_H
#define FUN_H

#include "def_gp.h"   // tipos y constantes usados en los prototipos

extern void   inicializar_centroides
              	(float cent[][DIMENSIONES]);

extern int    calc_centroides
		(float pal[][DIMENSIONES],
		 float cent[][DIMENSIONES],
		 int   *grupo,
		 int   num_pal
		);

extern double dist_pal
		(float *pal1,
		 float *pal2
		);

extern void   grupo_cercano
	        (int   num_pal,
	         float pal[][DIMENSIONES],
	         float cent[][DIMENSIONES],
	         int   *grupo
	        );

extern double validacion
            	(float  pal[][DIMENSIONES],
 	         struct cluster *grupos,
		 float  cent[][DIMENSIONES],
		 float  *compacidad
		);

extern void   analizar_areas
        	(struct cluster *grupos,
		 float  area[][TEMAS],
		 struct analisis *dist_area
		);

extern void calcular_medoides(
	float pal[][DIMENSIONES],
	struct cluster *grupos,
	struct medoide **medoides
);

extern void inicializar_codigos_unesco(
	struct unesco codigos_unesco[]
);

#endif // FUN_H
