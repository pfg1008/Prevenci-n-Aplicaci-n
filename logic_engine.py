# logic_engine.py
# Este archivo reemplaza a analysis.py

import pandas as pd
import json
import os

def mapear_nts_a_alelos(serie_snp: pd.Series, reglas_map: dict):
    """
    Toma una columna (Serie) de genotipos (ej: 'C/G') y la convierte en 
    una columna de alelos mapeados (ej: ['*1', '*2A']) usando un 
    diccionario de reglas (cargado desde el JSON).
    """
    nombre_columna_snp = serie_snp.name
    
    def convertir_celda_a_alelos(celda_genotipo: str, nombre_col: str):
        """
        Función interna. Convierte una sola celda (ej: 'T/T') 
        a una lista de alelos (ej: ['*3', '*3']).
        """
        # Asegurarnos de que la celda es un string antes de hacer split
        if not isinstance(celda_genotipo, str):
            celda_genotipo = str(celda_genotipo)
            
        nucleotidos = celda_genotipo.split('/')
        alelos_resultantes = []
        
        for nt in nucleotidos:
            # LÓGICA ORIGINAL: Si no se encuentra el nucleótido, se asume '*1'
            alelo_mapeado = reglas_map.get(nombre_col, dict()).get(nt, '*1')
            alelos_resultantes.append(alelo_mapeado)
            
        return alelos_resultantes
    
    # Aplica la conversión celda por celda a toda la columna
    serie_mapeada = serie_snp.apply(lambda celda: convertir_celda_a_alelos(celda, nombre_columna_snp))
    return serie_mapeada

def combinar_gen(lista_de_alelos_por_snp: list, gen: str):
    """
    Combina los alelos de múltiples SNPs de un gen en un diplotipo final.
    Importante: Esta función ORDENA el diplotipo final (ej: '*1/*4').
    """
    
    # 1. Obtener alelos únicos (excluyendo '*1')
    alelos_unicos = list({
        a for sublist in lista_de_alelos_por_snp 
        for a in sublist 
        if a != '*1'
    })
    
    # 2. Aplicar reglas de prioridad específicas del gen
    if gen == 'CYP2D6':
        alelos_set = set(alelos_unicos)
        tiene_1065852 = '*10*4' in alelos_set
        tiene_1135840 = '*10' in alelos_set
        tiene_3892097 = '*4' in alelos_set

        if tiene_1065852 and tiene_1135840 and tiene_3892097:
            alelos_unicos = ['*4']
        elif tiene_1065852 and tiene_1135840:
            alelos_unicos = ['*10']

    # 3. Construir el diplotipo final
    if len(alelos_unicos) == 0:
        return '*1/*1'
    elif len(alelos_unicos) == 1:
        return f'*1/{alelos_unicos[0]}'
    else:
        # Aquí se ORDENA el resultado, ej: ('*4', '*1') -> '*1/*4'
        return '/'.join(sorted(alelos_unicos[:2]))

def fenotipo_dpyd(geno: str) -> str:
    """Asigna fenotipo de DPYD basado en la 'dosis' de alelos *1."""
    if geno == '*1/*1':
        return 'Metabolizador normal'
    elif geno.count('*1') == 1:
        return 'Metabolizador intermedio'
    else:
        return 'Metabolizador lento'

def fenotipo_ugt1a1(geno: str) -> str:
    """Asigna fenotipo de UGT1A1 basado en la 'dosis' de alelos *1."""
    if geno == '*1/*1':
        return 'Metabolizador normal'
    elif geno.count('*1') == 1:
        return 'Metabolizador intermedio'
    else:
        return 'Metabolizador lento'

def run_full_analysis(df_genotipos_raw, mapa_fenotipo_cyp2d6):
    """
    Función principal que ejecuta todo el pipeline de análisis de pandas.
    Toma el DataFrame crudo y el mapa de fenotipos de CYP2D6.
    Devuelve un DataFrame final con todos los resultados.
    """
    
    # === 1. CARGAR REGLAS ===
    # Asume que 'reglas_alelos.json' está en la misma carpeta que este script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    json_path = os.path.join(script_dir, 'reglas_alelos.json')
    try:
        with open(json_path, 'r') as f:
            mapa_reglas_alelos = json.load(f)
    except FileNotFoundError:
        return None, "Error: No se encontró 'reglas_alelos.json'. Asegúrate de que está en la misma carpeta."
    except Exception as e:
        return None, f"Error al leer 'reglas_alelos.json': {e}"

    # === 2. PROCESAR GENOTIPOS RAW ===
    # El DataFrame ya viene con 'Sample/Assay' como índice.
    # Tenemos que procesar todas las columnas EXCEPTO 'Sample/Assay', que es el índice.
    
    # Limpia los nombres de columnas (ej: 'DPYD*2A' -> 'DPYD_2A')
    nombres_columnas_limpios = list(map(lambda x: x.replace('*','_'), df_genotipos_raw.columns))
    df_genotipos_raw.columns = nombres_columnas_limpios

    # Aplica la función de mapeo a cada columna
    df_alelos_mapeados = df_genotipos_raw.apply(
        lambda columna: mapear_nts_a_alelos(columna, mapa_reglas_alelos)
    )

    # === 3. COMBINAR ALELOS POR GEN ===
    df_resultados_finales = pd.DataFrame(index=df_genotipos_raw.index)

    df_resultados_finales['DPYD'] = df_alelos_mapeados[
        [c for c in df_alelos_mapeados.columns if 'DPYD' in c]
    ].apply(lambda fila: combinar_gen(fila.tolist(), 'DPYD'), axis=1)

    df_resultados_finales['UGT1A1'] = df_alelos_mapeados[
        [c for c in df_alelos_mapeados.columns if 'UGT1A1' in c]
    ].apply(lambda fila: combinar_gen(fila.tolist(), 'UGT1A1'), axis=1)

    df_resultados_finales['CYP2D6'] = df_alelos_mapeados[
        [c for c in df_alelos_mapeados.columns if 'CYP2D6' in c]
    ].apply(lambda fila: combinar_gen(fila.tolist(), 'CYP2D6'), axis=1)
    
    # === 4. ASIGNAR FENOTIPOS ===
    df_resultados_finales['Fenotipo_DPYD'] = df_resultados_finales['DPYD'].apply(fenotipo_dpyd)
    df_resultados_finales['Fenotipo_UGT1A1'] = df_resultados_finales['UGT1A1'].apply(fenotipo_ugt1a1)
    
    # Usamos el mapa de CYP2D6 que nos pasó la GUI
    # NOTA: La GUI carga 'Tabla comparacion.csv' y crea un mapa.
    # La GUI lo llama 'cyp2d6_phenotype_map' y lo pasa a esta función.
    # El mapa de la GUI es {Diplotipo: "Fenotipo;..."}, ej: {'*1/*4': 'Intermediate Metabolizer;...'}
    # Debemos extraer solo el fenotipo.
    
    def map_cyp2d6_pheno(geno_str, pheno_map):
        phenotype_info = pheno_map.get(geno_str, "Indeterminate")
        phenotype_en = phenotype_info.split(';')[0].strip().replace(" Metabolizer", "")
        
        phenotype_map_es = {
            "Normal": "Metabolizador normal",
            "Intermediate": "Metabolizador intermedio",
            "Poor": "Metabolizador lento",
            "Ultrarapid": "Metabolizador ultrarrápido",
            "Indeterminate": "Indeterminado"
        }
        return phenotype_map_es.get(phenotype_en, "Indeterminado")

    df_resultados_finales['Fenotipo_CYP2D6'] = df_resultados_finales['CYP2D6'].apply(
        lambda geno: map_cyp2d6_pheno(geno, mapa_fenotipo_cyp2d6)
    )

    return df_resultados_finales, None


def get_recommendations(phenotypes):
    """
    Devuelve recomendaciones terapéuticas.
    (Esta función se ha movido desde analysis.py)
    """
    recs = {}
    
    # Palabras clave para poner en negrita
    keywords = [
        "reducir dosis", "reducción de la dosis", "evitar el uso", "riesgo aumentado",
        "alternativa terapéutica", "fármaco alternativo", "terapia endocrina alternativa",
        "fracaso terapéutico", "toxicidad grave o mortal", "toxicidad aumentada"
    ]

    def highlight_keywords(text):
        """Envuelve las palabras clave en <b> para ReportLab."""
        for keyword in keywords:
            text = text.replace(keyword, f"<b>{keyword}</b>")
            text = text.replace(keyword.capitalize(), f"<b>{keyword.capitalize()}</b>")
        return text

    # DPYD
    dpyd_pheno = phenotypes.get('DPYD', 'Indeterminado')
    if dpyd_pheno == 'Metabolizador normal':
        rec_text = 'Dosis estándar según ficha técnica.'
    elif dpyd_pheno == 'Metabolizador intermedio':
        rec_text = 'Riesgo de toxicidad aumentada. Considerar una reducción de la dosis inicial del 50% seguida de titulación según tolerancia.'
    elif dpyd_pheno == 'Metabolizador lento':
        rec_text = 'Alto riesgo de toxicidad grave o mortal. Evitar el uso de fluoropirimidinas. Considerar un fármaco alternativo.'
    else:
        rec_text = 'Fenotipo indeterminado. No se pueden realizar recomendaciones.'
    recs['DPYD'] = highlight_keywords(rec_text)

    # CYP2D6
    cyp2d6_pheno = phenotypes.get('CYP2D6', 'Indeterminado')
    if cyp2d6_pheno in ['Metabolizador normal', 'Metabolizador ultrarrápido']:
        rec_text = 'Dosis estándar según ficha técnica.'
    elif cyp2d6_pheno == 'Metabolizador intermedio':
        rec_text = 'Riesgo de menor eficacia. Considerar una terapia endocrina alternativa (ej. inhibidor de la aromatasa).'
    elif cyp2d6_pheno == 'Metabolizador lento':
        rec_text = 'Alto riesgo de fracaso terapéutico. Se recomienda el uso de una terapia endocrina alternativa (ej. inhibidor de la aromatasa).'
    else:
        rec_text = 'Fenotipo indeterminado. No se pueden realizar recomendaciones.'
    recs['CYP2D6'] = highlight_keywords(rec_text)

    # UGT1A1
    ugt1a1_pheno = phenotypes.get('UGT1A1', 'Indeterminado')
    if ugt1a1_pheno == 'Metabolizador normal':
        rec_text = 'Dosis estándar según ficha técnica.'
    elif ugt1a1_pheno == 'Metabolizador intermedio':
        rec_text = 'Riesgo aumentado de neutropenia. Considerar iniciar con la dosis estándar; vigilar toxicidad hematológica.'
    elif ugt1a1_pheno == 'Metabolizador lento':
        rec_text = 'Alto riesgo de neutropenia grave. Se recomienda una reducción de la dosis inicial de al menos un 30%.'
    else:
        rec_text = 'Fenotipo indeterminado. No se pueden realizar recomendaciones.'
    recs['UGT1A1'] = highlight_keywords(rec_text)
    
    return recs