## Post-optimización de parámetros

[Stackspopulations](https://catchenlab.life.illinois.edu/stacks/comp/populations.php)

El catálogo y el SNP calling de `gstacks` se hicieron con 53 individuos. `Populations` filtra, esto valida el dataset final.

Entonces...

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

Para checar número de loci y SNPs por cada -p:

```bash
grep -H "^Kept" populations/RF53_m3M5n6_p*/populations.log
```
---

**Results**

`m3M5n6`, 53 individuos

*Conforme baja -p, los loci y SNPs suben*

| `-p` | Loci conservados | SNPs (sitios variantes) |
|---|---|---|
| 6 | 16,921 | 10,967 |
| 5 | 29,951 | 20,522 |
| 4 | 41,172 | 28,995 |

---

## VCF tools

Calculo los datos faltantes primeramente por individuo para las tres corridas (-p 4,5,6).

```bash
for p in 4 5 6; do vcftools --vcf RF53_m3M5n6_p${p}/populations.snps.vcf --missing-indv --out RF53_m3M5n6_p${p}/miss; done
```
El archivo `.imiss` es el output, el cual muestra la fracción de genotipos faltantes por individuo.

Para ver los peores individuos con mayor missing data de cada corrida:

```bash
for p in 4 5 6; do echo "== p$p"; sort -k5,5nr RF53_m3M5n6_p${p}/miss.imiss | head -10; done
```
---

**¿Qué se observó?**

Los datos faltantes suben al bajar `-p`.

`-p 6` mostró un menor número de individuos con datos faltantes.

### Datos faltantes por individuo (`-p 6`)

| INDV | SNPs_evaluados | N_GENO_FILTERED | N_MISS | F_MISS |
|---|---|---|---|---|
| AN4 | 10,967 | 0 | 3,819 | 0.348 |
| LI15 | 10,967 | 0 | 3,581 | 0.327 |
| PS3 | 10,967 | 0 | 3,566 | 0.325 |
| EP24 | 10,967 | 0 | 2,727 | 0.249 |
| BS2 | 10,967 | 0 | 2,725 | 0.248 |
| IA31 | 10,967 | 0 | 2,390 | 0.218 |
| PS9 | 10,967 | 0 | 2,176 | 0.198 |
| PS11 | 10,967 | 0 | 2,125 | 0.194 |
| PS4 | 10,967 | 0 | 1,915 | 0.175 |
| EP1 | 10,967 | 0 | 1,576 | 0.144 |


- Se excluyeron tres individuos (> 30% MD): `AN4` | `LI15` | `PS3`

En `/populations`:

```bash
printf "AN4\nLI15\nPS3\n" > lista.txt
```

```bash
cat lista.txt
```

Se remueve de cada VCF los individuos con más missing data. Se produce un VCF nuevo con 50 individuos y los mismos SNPs:

```bash
for p in 4 5 6; do vcftools --vcf RF53_m3M5n6_p${p}/populations.snps.vcf --remove lista.txt --recode --recode-INFO-all --out RF53_m3M5n6_p${p}/clean50; done
```

`grep` lee los 3 archivos:

```bash
grep -H "kept" RF53_m3M5n6_p*/clean50.log
```

| `-p` | Individuos antes | Individuos conservados | Sitios (SNPs) conservados |
|---|---|---|---|
| 4 | 53 | 50 | 28,995 de 28,995 |
| 5 | 53 | 50 | 20,522 de 20,522 |
| 6 | 53 | 50 | 10,967 de 10,967 |

