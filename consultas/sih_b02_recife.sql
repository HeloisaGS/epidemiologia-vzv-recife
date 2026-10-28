-- Fonte: Base dos Dados, tabela br_ms_sih.aihs_reduzidas (SIH/SUS)
-- Executada em: 28/10/2026 no BigQuery (Sandbox)
-- Resultado: 827 linhas (internações por B02, Recife como residência OU hospital)
-- Observações:
--   * sigla_uf vem null nessa tabela, então não filtra por UF
--   * cid_principal_categoria vem null; o CID está em cid_principal_subcategoria
--   * município com 6 dígitos (Recife = 261160)

SELECT
  ano,
  mes,
  id_aih,
  data_internacao,
  id_municipio_paciente,
  id_municipio_estabelecimento,
  idade_paciente,
  unidade_medida_idade_paciente,
  sexo_paciente,
  cid_principal_categoria,
  cid_principal_subcategoria,
  indicador_obito,
  quantidade_dias_permanencia
FROM `basedosdados.br_ms_sih.aihs_reduzidas`
WHERE ano BETWEEN 2008 AND 2025
  AND cid_principal_subcategoria LIKE 'B02%'
  AND (CAST(id_municipio_paciente AS STRING) = '261160'
       OR CAST(id_municipio_estabelecimento AS STRING) = '261160')