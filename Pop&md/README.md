## Post-optimización de parámetros

[Stacks~populations]([https://devonderaad.github.io/RADstackshelpR/index.html](https://catchenlab.life.illinois.edu/stacks/comp/populations.php))

Corremos un populations con filtros:

```bash
for p in 4 5 6; do mkdir -p ../populations/RF53_m3M5n6_p${p}; nohup populations -P ./RF53_m3_M5n6 -M ../barcodes/popmap_top56_sinE.tsv -O ../populations/RF53_m3M5n6_p${p}/ -t 8 -p ${p} -r 0.80 --min-maf 0.05 --max-obs-het 0.5 --write-single-snp --vcf &> ../populations_final_RF53_m3M5n6_p${p} & done
```
Where

- `-M` mismo --popmap original
- `-P` ./RF53_m3_M5n6 es el ensamblaje final
- `-O` output de cada corrida en su respectiva carpeta
- `-r 0.80` un locus debe estar genotipado en al menos 80% de sus individuos y tiene efecto con **-p**
- `-p n`  número de poblaciones donde un locus debe estar presente para procesar un locus (e.g. *-p 6*, el locus debe superar el 80% en las 6 pob)
- `--min-maf 0.05` remueve sitios nucleotídicos en un locus cuyo alelo menos frecuente tenga una frecuencia <5%. 
- `--max-obs-het 0.05` la heterocigosidad observada máxima requerida para procesar un sitio en un locus
- `--write-single-snp` restringe el análisis a solamente el primer SNP por locus
- `--vcf` el output de los SNPs y haplotipos en formato de llamado de variantes xd (VCF)

---

## VCF tools

