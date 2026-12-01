#!/bin/bash
# Ejecuta la version serie y compara con la referencia.
# Uso:  ./ejecutar_s.sh [num_palabras]
#   sin argumento -> todas las palabras, compara con res.out
#   con 1000      -> compara con res1000.out
DATOS=../ARQ/pwembed

./grupopal_s $DATOS/vecpal.dat $DATOS/campos.dat $1

if [ -z "$1" ]; then REF=res.out; else REF=res$1.out; fi
if [ -f "$REF" ]; then
  diff "$REF" vecpal_s.out > /dev/null && echo ">> Resultados IGUALES a $REF" || echo ">> Resultados DISTINTOS de $REF (diff $REF vecpal_s.out)"
fi
