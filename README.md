# Sensibilidade da predição funcional à exclusão de ASVs candidatas a organelas

Das cinco ASVs candidatas identificadas na triagem, quatro estavam na tabela original de entrada do PICRUSt2. Elas correspondiam a 26.851 das 1.582.007 leituras radiculares da entrada (1,70%) e a 13 leituras da biblioteca de solo. Após a exclusão, a matriz de entrada passou de 2.755 para 2.751 ASVs. O filtro NSTI de 2,0 deixou 2.748 ASVs em 17 bibliotecas.

O recálculo reutilizou as predições por ASV arquivadas da execução original do PICRUSt2 2.6.2. Foram refeitas a normalização das contagens, a agregação de KOs e ECs e a inferência de vias MetaCyc por comunidade com MinPath e GLPK 5.0. Antes da exclusão, esse procedimento reproduziu as tabelas arquivadas de KO, EC e MetaCyc. O posicionamento filogenético e a predição de famílias gênicas por ASV foram mantidos fixos.

As comparações por genótipo incluíram as 16 amostras radiculares e preservaram o ajuste por lote e as permutações restritas dentro de lote. O solo foi mantido como referência descritiva.

| Medida | Original | Sem as ASVs candidatas |
| --- | ---: | ---: |
| NSTI ponderado médio das raízes | 0,0696 | 0,0650 |
| KOs com abundância positiva nas 17 bibliotecas | 8.364 | 8.361 |
| PERMANOVA dos KOs, pseudo-F | 3,904 | 4,202 |
| PERMANOVA dos KOs, p exato | 0,00515 | 0,00437 |
| Shannon dos KOs, p exato | 0,15952 | 0,04350 |
| Vias MetaCyc avaliadas | 534 | 534 |
| Vias com q < 0,05 nas duas rodadas | 104 | 62 |

Das vias selecionadas nas duas rodadas, 57 apareceram em ambas as análises. Entre as 20 vias exibidas na Figura 10 original, 14 ficaram na lista filtrada. A via de degradação de metilfosfonato II (PWY-7399) teve q de 0,0677 e 0,0707 após o filtro.

As tabelas [KO](comparacao/comparacao_KO.csv), [MetaCyc](comparacao/comparacao_MetaCyc.csv) e [vias da Figura 10](comparacao/comparacao_top20_Figura10.csv) detalham as comparações. O painel de sensibilidade está disponível em [PNG](Figura_10_sensibilidade_sem_organelas.png) e [SVG](Figura_10_sensibilidade_sem_organelas.svg). A [matriz](feature_table_sem_asvs_candidatas.tsv) e o [FASTA filtrado](sequences_sem_asvs_candidatas.fasta) têm os mesmos identificadores e estão prontos para uma execução integral.

Os scripts [Python](../../scripts/PICRUSt2/sensibilidade_organelas.py) e [R](../../scripts/PICRUSt2/comparar_sensibilidade_organelas.R) registram a filtragem, o recálculo e a comparação. No Windows, a execução do código oficial do MinPath usou `glpsol.exe` no PATH e limpeza de arquivos temporários com Python. Para gerar o painel de comparação, execute [o script da figura](../../scripts/PICRUSt2/gerar_figura10_sensibilidade.R) no R com o diretório deste resultado como argumento e localidade UTF-8. [Código-fonte do PICRUSt2 2.6.2](https://github.com/picrust/picrust2/tree/v2.6.2)

## Execução integral no Ubuntu

No terminal do Ubuntu que contém o ambiente usado na análise original, execute o comando abaixo com o Conda disponível.

```bash
conda run --no-capture-output -n picrust2 python /mnt/c/Users/mayco/Documents/TCC/Material_Suplementar_Reprodutibilidade/scripts/PICRUSt2/executar_picrust2_integral.py
```

Se a linha colada começar com `^[[200~`, pressione Ctrl+C e digite à mão `reset`. Depois que o prompt voltar, digite à mão `bind 'set enable-bracketed-paste off'` e tente colar o comando novamente. Se o Conda informar que o ambiente `picrust2` está ausente, confira os nomes e caminhos com `conda env list`.

O [script de execução integral](../../scripts/PICRUSt2/executar_picrust2_integral.py) verifica as entradas e a versão 2.6.2. Ele usa EPA-NG, um processo e lotes de até 100 sequências por chamada, seguindo a configuração da execução original. O script escreve o log e as saídas verificadas em uma nova pasta `resultados/picrust2_tcc_sem_organelas_*`. O log termina com `CONCLUIDO: KO, EC e MetaCyc validados` após a verificação. Os intermediários ficam na pasta Linux indicada no log.
