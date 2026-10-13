#!/usr/bin/env Rscript
# Read-only audit. Run from project root; optional argument: local Hallmark GMT.
suppressPackageStartupMessages(library(Matrix))
input <- 'data/raw/K562_Day14_CRISPRi.Rds'
out <- 'results/preliminary_audit'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write_csv <- function(x, name) write.csv(x, file.path(out,paste0(name,'.csv')), row.names=FALSE, na='NA')
fingerprint <- tools::md5sum(input)
x <- readRDS(input)
stopifnot('Seurat' %in% class(x))
m <- attr(x,'meta.data'); assays <- attr(x,'assays')
stopifnot(is.data.frame(m), !anyDuplicated(rownames(m)))
# Use stored attributes, avoiding Seurat dispatch and any object conversion/update.
map_names <- function(a, which, layer) {
  z <- attr(a,which); dn <- attr(z,'dimnames'); dims <- attr(z,'dim')
  stopifnot(length(dims)==2, layer %in% dn[[2]])
  raw <- z; attributes(raw) <- NULL
  dn[[1]][matrix(raw,nrow=dims[1],ncol=dims[2])[,match(layer,dn[[2]])]]
}
inv <- data.frame(item=c('input','class','stored_Seurat_version','project','active_assay','cells','metadata_columns','reductions','graphs','neighbors','duplicate_cell_names'),
 value=c(input,paste(class(x),collapse=';'),as.character(attr(x,'version')),attr(x,'project.name'),attr(x,'active.assay'),nrow(m),ncol(m),paste(names(attr(x,'reductions')),collapse=';'),paste(names(attr(x,'graphs')),collapse=';'),paste(names(attr(x,'neighbors')),collapse=';'),anyDuplicated(rownames(m))))
write_csv(inv,'object_inventory')
write_csv(data.frame(field=names(m),class=vapply(m,function(z)paste(class(z),collapse=';'),''),unique_values=vapply(m,function(z)length(unique(z)),0L),missing=vapply(m,function(z)sum(is.na(z)),0L),blank=vapply(m,function(z)sum(!is.na(z)&trimws(as.character(z))==''),0L),nonfinite=vapply(m,function(z)if(is.numeric(z))sum(!is.finite(z)&!is.na(z)) else 0L,0L)),'metadata_inventory')
write_csv(do.call(rbind,lapply(names(m)[!vapply(m,is.numeric,TRUE)],function(n){t<-table(m[[n]],useNA='ifany');data.frame(field=n,value=names(t),cells=as.integer(t))})),'metadata_categories')
li <- list(); gi <- list(); ai <- list()
for(an in names(assays)) {
 a<-assays[[an]]; layers<-attr(a,'layers')
 if(is.null(layers)) stop('This audit requires stored Assay5 layers; inspect older assay structure explicitly.')
 ai[[an]]<-data.frame(assay=an,class=paste(class(a),collapse=';'),layers=paste(names(layers),collapse=';'),default_layer_index=attr(a,'default'),feature_metadata_rows=nrow(attr(a,'meta.data')))
 for(ln in names(layers)) {
  z<-layers[[ln]]; fn<-map_names(a,'features',ln); cn<-map_names(a,'cells',ln)
  stopifnot(length(fn)==nrow(z),length(cn)==ncol(z),!anyDuplicated(cn))
  vals<-if(inherits(z,'sparseMatrix')) z@x else as.vector(z)
  li[[paste(an,ln)]]<-data.frame(assay=an,layer=ln,class=class(z)[1],genes=nrow(z),cells=ncol(z),stored_values=length(vals),missing_values=sum(is.na(vals)),nonfinite_values=sum(!is.finite(vals)),negative_values=sum(vals<0,na.rm=TRUE),implicit_zeros_are_missing=FALSE,duplicate_genes=sum(duplicated(fn)),missing_gene_names=sum(is.na(fn)|fn==''),cells_absent_from_metadata=sum(!cn %in% rownames(m)))
  gi[[paste(an,ln)]]<-data.frame(assay=an,layer=ln,feature_index=seq_along(fn),gene=fn,duplicated=duplicated(fn)|duplicated(fn,fromLast=TRUE),ensembl_like=grepl('^ENSG[0-9]+',fn),mitochondrial_prefix=grepl('^MT-',fn))
 }
}
write_csv(do.call(rbind,ai),'assay_inventory'); write_csv(do.call(rbind,li),'layer_inventory'); genes<-do.call(rbind,gi); write_csv(genes,'gene_inventory')
a<-assays[['RNA']]; counts<-attr(a,'layers')[['counts']]
stopifnot(inherits(counts,'dgCMatrix'),all(is.finite(counts@x)),all(counts@x>=0))
fn<-map_names(a,'features','counts'); cn<-map_names(a,'cells','counts')
stopifnot(setequal(cn,rownames(m)),!anyDuplicated(fn))
m<-m[match(cn,rownames(m)),,drop=FALSE]
lib<-Matrix::colSums(counts); detected<-diff(counts@p)
# Explicit stored zeros must not count as detected genes.
if(any(counts@x==0)) detected<-Matrix::colSums(counts>0)
mt<-grepl('^MT-',fn); pct<-if(any(mt))100*Matrix::colSums(counts[mt,,drop=FALSE])/lib else rep(NA_real_,length(lib))
qc<-data.frame(nCount_RNA=lib,nFeature_RNA=detected,percent.mt=pct)
write_csv(data.frame(metric=names(qc),available_in_metadata=names(qc)%in%names(m),max_absolute_difference=vapply(names(qc),function(n)if(n %in% names(m))max(abs(qc[[n]]-m[[n]]),na.rm=TRUE) else NA_real_,0)),'qc_metadata_validation')
# Provisional, fixed exploratory gate; upper-tail groups are flagged, not removed.
pass<-is.finite(lib)&is.finite(detected)&is.finite(pct)&lib>=1000&detected>=500&pct<15
write_csv(data.frame(rule=c('nCount_RNA >= 1000','nFeature_RNA >= 500','percent.mt < 15','all three finite','combined'),failed_cells=c(sum(lib<1000,na.rm=TRUE),sum(detected<500,na.rm=TRUE),sum(pct>=15,na.rm=TRUE),sum(!is.finite(lib)|!is.finite(detected)|!is.finite(pct)),sum(!pass))),'provisional_qc_rules')
g<-as.character(m$Guide); g[is.na(g)]<-'<MISSING>'; g[trimws(g)=='']<-'<BLANK>'
labels<-sort(unique(g)); ann<-data.frame(guide_id=sprintf('G%03d',seq_along(labels)),Guide=labels,target_gene=NA_character_,guide_sequence=NA_character_,control_status='unknown',parsing_status='ambiguous_unparsed',parsing_note='Requires manual review; no inferred target')
for(i in seq_along(labels)) {
 s<-labels[i]
 if(grepl('^[A-Za-z0-9.-]+_[ACGT]{20}$',s)) {
  ann$target_gene[i]<-sub('_[ACGT]{20}$','',s); ann$guide_sequence[i]<-sub('^.*_','',s)
  ann$control_status[i]<-'not_control_by_label'; ann$parsing_status[i]<-'parsed_target_sequence'; ann$parsing_note[i]<-'Syntactic label parse only; target identity not externally validated'
 } else if(grepl('^INTERGENIC_CONTROL(_+INTERGENIC_CONTROL|_target_version_[0-9]+\\.[0-9]+_spacer_number_[0-9]+_spacer_target__INTERGENIC_CONTROL)_[ACGT]{20}$',s)) {
  ann$guide_sequence[i]<-sub('^.*_','',s); ann$control_status[i]<-'intergenic_control'; ann$parsing_status[i]<-'parsed_explicit_intergenic'; ann$parsing_note[i]<-'Explicit intergenic control label; no target gene assigned'
 }
}
ann$sequence_shared_by_labels<-!is.na(ann$guide_sequence)&(duplicated(ann$guide_sequence)|duplicated(ann$guide_sequence,fromLast=TRUE))
write_csv(ann,'guide_annotation')
ix<-split(seq_along(g),factor(g,levels=labels)); coverage<-ann
coverage$cells_before_qc<-lengths(ix); coverage$cells_after_qc<-vapply(ix,function(j)sum(pass[j]),0L)
coverage$retained_fraction<-coverage$cells_after_qc/coverage$cells_before_qc
write_csv(coverage,'guide_cell_counts'); write_csv(coverage[,c('target_gene','guide_id','Guide','guide_sequence','control_status','parsing_status','cells_before_qc','cells_after_qc')],'target_by_guide_coverage')
targets<-sort(unique(na.omit(ann$target_gene)))
elig<-do.call(rbind,lapply(targets,function(t){z<-coverage[!is.na(coverage$target_gene)&coverage$target_gene==t,]; data.frame(target_gene=t,observed_guide_labels=nrow(z),unique_sequences=length(unique(z$guide_sequence)),exactly_four_guides=nrow(z)==4&&!any(z$sequence_shared_by_labels),min_cells_before_qc=min(z$cells_before_qc),min_cells_after_qc=min(z$cells_after_qc),all_guides_at_least_210_before=all(z$cells_before_qc>=210),all_guides_at_least_210_after=all(z$cells_after_qc>=210))}))
elig$eligible_before_qc<-with(elig,exactly_four_guides&all_guides_at_least_210_before); elig$eligible_after_qc<-with(elig,exactly_four_guides&all_guides_at_least_210_after)
write_csv(elig,'target_four_guide_eligibility')
summ<-function(v){v<-v[is.finite(v)];if(!length(v))return(rep(NA_real_,8));c(min(v),quantile(v,c(.01,.25,.5,.75,.99),names=FALSE),max(v),mean(v))}
qs<-do.call(rbind,lapply(c('before','after'),function(st)do.call(rbind,lapply(names(qc),function(n){j<-if(st=='before')rep(TRUE,nrow(m))else pass; s<-summ(qc[[n]][j]);data.frame(stage=st,metric=n,cells=sum(j),missing=sum(is.na(qc[[n]][j])),min=s[1],p01=s[2],q25=s[3],median=s[4],q75=s[5],p99=s[6],max=s[7],mean=s[8])}))))
write_csv(qs,'qc_overall')
gq<-coverage[,c('guide_id','Guide','target_gene','control_status','cells_before_qc','cells_after_qc','retained_fraction')]
for(n in names(qc)) {
 gq[[paste0(n,'_median_before')]]<-vapply(ix,function(j)median(qc[[n]][j]),0)
 gq[[paste0(n,'_median_after')]]<-vapply(ix,function(j)if(any(pass[j]))median(qc[[n]][j[pass[j]]])else NA_real_,0)
 v<-gq[[paste0(n,'_median_before')]]; sc<-mad(v,na.rm=TRUE)
 gq[[paste0(n,'_extreme')]]<-if(is.finite(sc)&&sc>0)abs(v-median(v,na.rm=TRUE))>3*sc else rep(FALSE,length(v))
}
gq$flagged_extreme<-Reduce(`|`,gq[grepl('_extreme$',names(gq))]); write_csv(gq,'guide_qc'); write_csv(gq[gq$flagged_extreme,],'flagged_extreme_guides');write_csv(gq[gq$control_status=='intergenic_control',],'intergenic_control_coverage_qc')
ctsummary<-list()
for(n in c('orig.ident','modality')) {
 v<-as.character(m[[n]]);v[is.na(v)]<-'<MISSING>';v[v=='']<-'<BLANK>'
 tb<-table(factor(g,levels=labels),v); write_csv(data.frame(guide_id=ann$guide_id,Guide=labels,as.data.frame.matrix(tb),check.names=FALSE),paste0('Guide_by_',n))
 ctsummary[[n]]<-data.frame(variable=n,levels=ncol(tb),guides_with_one_level=sum(rowSums(tb>0)==1),total_guides=nrow(tb),max_guide_level_fraction_min=min(apply(tb,1,max)/rowSums(tb)))
 write_csv(as.data.frame(table(control_status=ann$control_status[match(g,ann$Guide)],value=v)),paste0('control_status_by_',n))
}
write_csv(do.call(rbind,ctsummary),'confounding_summary')
# Descriptive only: library-size normalization to 10,000, no fitting or tests.
ctrl<-ann$control_status[match(g,ann$Guide)]=='intergenic_control'; kd<-list()
target_rows<-match(targets,fn); target_counts<-counts[target_rows[!is.na(target_rows)],,drop=FALSE]
rownames(target_counts)<-targets[!is.na(target_rows)]
for(t in targets) {
 fi<-which(fn==t); relevant<-which(ann$target_gene==t)
 for(st in c('before','after')) {
  keep<-if(st=='before')rep(TRUE,length(g))else pass; cj<-which(ctrl&keep)
  expr<-if(length(fi)==1)as.numeric(target_counts[t,])/lib*10000 else rep(NA_real_,length(g))
  for(k in relevant) {
   j<-ix[[k]];j<-j[keep[j]]; valid<-length(fi)==1&&length(j)>0&&length(cj)>0
   gm<-if(valid)mean(expr[j])else NA_real_; cm<-if(valid)mean(expr[cj])else NA_real_
   kd[[length(kd)+1L]]<-data.frame(target_gene=t,guide_id=ann$guide_id[k],Guide=ann$Guide[k],stage=st,guide_modality=paste(sort(unique(m$modality[j])),collapse=';'),control_modality=paste(sort(unique(m$modality[cj])),collapse=';'),guide_cells=length(j),control_cells=length(cj),gene_status=if(length(fi)==1)'exact_match'else 'absent_or_ambiguous',mean_normalized_guide=gm,mean_normalized_intergenic=cm,percent_detected_guide=if(valid)100*mean(expr[j]>0)else NA_real_,percent_detected_intergenic=if(valid)100*mean(expr[cj]>0)else NA_real_,guide_to_control_ratio=if(is.finite(cm)&&cm>0)gm/cm else NA_real_,percent_reduction=if(is.finite(cm)&&cm>0)100*(1-gm/cm)else NA_real_,log2_ratio=if(is.finite(cm)&&cm>0&&gm>0)log2(gm/cm)else NA_real_)
  }
 }
}
kd<-do.call(rbind,kd);write_csv(kd,'target_knockdown_descriptive')
plot_png<-function(name,w,h,draw){png(file.path(out,name),width=w,height=h,res=130);on.exit(dev.off());draw()}
plot_png('01_qc_distributions.png',1500,500,function(){par(mfrow=c(1,3),mar=c(4,4,3,1));for(n in names(qc)){hist(qc[[n]],breaks=60,main=n,xlab=n,col='#6195b8',border='white');abline(v=if(n=='nCount_RNA')1000 else if(n=='nFeature_RNA')500 else 15,col='#b33b38',lwd=2,lty=2)}})
plot_png('02_guide_coverage.png',1400,650,function(){par(mar=c(5,5,3,1));ord<-order(coverage$cells_before_qc);plot(seq_along(ord),coverage$cells_before_qc[ord],pch=16,col=ifelse(coverage$control_status[ord]=='intergenic_control','#d77b25','#377da7'),xlab='Guides ranked by cell count (identities in CSV)',ylab='Cells',main='Guide coverage before and after provisional QC');points(seq_along(ord),coverage$cells_after_qc[ord],pch=1);abline(h=210,col='red',lty=2);legend('topleft',c('Target/other','Intergenic','After QC','210 cells'),col=c('#377da7','#d77b25','black','red'),pch=c(16,16,1,NA),lty=c(NA,NA,NA,2),bty='n')})
plot_png('03_target_knockdown_dotplot.png',1500,max(700,30*length(targets)),function(){
 d<-kd[kd$stage=='after',]; par(mar=c(5,8,4,8));plot(NA,xlim=c(.5,5.5),ylim=c(.5,length(targets)+.5),xaxt='n',yaxt='n',xlab='Guide within target (alphabetical original label)',ylab='',main='Descriptive target expression after provisional QC\nColor: log2 guide/control mean; dot area: percent detected')
 axis(1,at=1:5,labels=c('1','2','3','4','Pooled controls'));axis(2,at=seq_along(targets),labels=targets,las=2,cex.axis=.8);abline(h=seq_along(targets),col='#eeeeee')
 pal<-colorRampPalette(c('#2166ac','white','#b2182b'))(101)
 for(y in seq_along(targets)){z<-d[d$target_gene==targets[y],]; for(k in seq_len(nrow(z))){r<-z$log2_ratio[k]; if(is.finite(r))points(k,y,pch=21,bg=pal[round((max(-2,min(2,r))+2)/4*100)+1],cex=2.8*sqrt(z$percent_detected_guide[k]/100))};if(nrow(z)&&is.finite(z$percent_detected_intergenic[1]))points(5,y,pch=21,bg='white',cex=2.8*sqrt(z$percent_detected_intergenic[1]/100))}
 legend('topright',inset=c(-.15,0),xpd=TRUE,legend=c('<= -2','-1','0','+1','>= +2'),pt.bg=pal[c(1,26,51,76,101)],pch=21,pt.cex=2,bty='n',title='log2 ratio');legend('bottomright',inset=c(-.15,0),xpd=TRUE,legend=c('25%','50%','100%'),pch=21,pt.cex=2.8*sqrt(c(.25,.5,1)),bty='n',title='Detected')
})
# Search local project data and installed GMT resources only; never download.
args<-commandArgs(trailingOnly=TRUE)
search_roots<-unique(c('.',.libPaths()))
gmts<-unique(unlist(lapply(search_roots,function(p)list.files(p,pattern='\\.gmt$',recursive=TRUE,full.names=TRUE,ignore.case=TRUE))))
if(length(args))gmts<-unique(c(args[1],gmts))
sets<-list(); source<-character()
for(p in gmts){lines<-strsplit(readLines(p,warn=FALSE),'\t',fixed=TRUE);for(z in lines)if(length(z)>2&&grepl('^HALLMARK_',z[1])){key<-paste(p,z[1],sep='::');sets[[key]]<-unique(z[-c(1,2)]);source[key]<-p}}
if(length(sets)) {
 hs<-do.call(rbind,lapply(names(sets),function(k){s<-sets[[k]];present<-intersect(s,fn);data.frame(source=source[k],gene_set=sub('^.*::','',k),set_genes=length(s),present_genes=length(present),coverage_fraction=length(present)/length(s),missing_genes=paste(setdiff(s,fn),collapse=';'))}));write_csv(hs,'hallmark_gene_set_coverage')
 hallmark_note<-paste('Hallmark exact-name coverage computed for',nrow(hs),'sets; inspect source and identifier compatibility in CSV.')
} else {
 hallmark_note<-paste('No local Hallmark GMT found. Needed: a local human Hallmark gene-symbol GMT named hallmark_human_symbols.gmt (one tab-separated row per set: HALLMARK_NAME, description, then gene symbols). An MSigDB human h.all symbols GMT can be used directly under its original filename. Supply its path as the first script argument. Alternatively install msigdbr plus its human MSigDB data/cache and export collection H as a symbols GMT; this script does not download or query msigdbr. Searched recursively:',paste(search_roots,collapse=', '))
}
writeLines(c(hallmark_note,paste('GMT files inspected:',paste(gmts,collapse='; '))),file.path(out,'hallmark_availability.txt'))
stopifnot(identical(unname(fingerprint),unname(tools::md5sum(input))))
write_csv(data.frame(path=input,md5_before=unname(fingerprint),md5_after=unname(tools::md5sum(input)),unchanged=TRUE),'input_integrity')
notes<-c('PRELIMINARY READ-ONLY AUDIT',sprintf('Input: %s; %s cells, %s RNA genes, %s guide labels.',input,nrow(m),nrow(counts),nrow(ann)),
 sprintf('Parsed target genes: %s; intergenic control guides: %s; ambiguous labels: %s.',length(targets),sum(ctrl[match(labels,g)]),sum(ann$parsing_status=='ambiguous_unparsed')),
 sprintf('Provisional QC retains %s/%s cells. Rules: counts >=1000, features >=500, percent.mt <15; all metrics finite.',sum(pass),length(pass)),
 'These are provisional permissive screening thresholds, not a validated K562 QC policy. No upper RNA/feature gate or doublet detection was applied. Input distributions may reflect prior filtering; provenance is unavailable.',
 sprintf('RNA QC medians: counts %.0f, detected genes %.0f, percent.mt %.3f. Mitochondrial features: %s; Ensembl-like features: %s. No missing metadata values: %s; no missing stored count values: %s.',median(lib),median(detected),median(pct),sum(mt),sum(grepl('^ENSG[0-9]+',fn)),!anyNA(m),!anyNA(counts@x)),
 sprintf('Intergenic controls: %s cells across %s guides; per-guide cell count range %s-%s. All have >=210 cells after QC: %s.',sum(ctrl),sum(coverage$control_status=='intergenic_control'),min(coverage$cells_before_qc[coverage$control_status=='intergenic_control']),max(coverage$cells_before_qc[coverage$control_status=='intergenic_control']),all(coverage$cells_after_qc[coverage$control_status=='intergenic_control']>=210)),
 sprintf('Exactly four distinct observed guides: %s targets. All four >=210 cells: %s before and %s after QC.',sum(elig$exactly_four_guides),sum(elig$eligible_before_qc),sum(elig$eligible_after_qc)),
 paste('Eligible after QC:',paste(elig$target_gene[elig$eligible_after_qc],collapse=', ')),
 sprintf('Guide groups flagged by >3 scaled MAD from the median of guide medians for any QC metric: %s.',sum(gq$flagged_extreme)),
 'Extreme flags are descriptive, equally weight guides, and do not exclude cells. A zero MAD yields no flag. Perturbation biology can change QC metrics.',
 paste('orig.ident levels:',length(unique(m$orig.ident)),'; modality levels:',paste(sort(unique(m$modality)),collapse=', ')),
 paste('Observed control modalities:',paste(unique(m$modality[ctrl]),collapse=', '),'; targeted/other modalities:',paste(unique(m$modality[!ctrl]),collapse=', '),'. Each of the',sum(rowSums(table(g,m$modality)>0)==1),'guide labels occurs in only one modality. Guide identity and modality are therefore confounded; the dataset name alone does not justify treating every cell as CRISPRi.'),
 'See Guide_by_* and control_status_by_* CSVs: constant orig.ident cannot assess batch effects; guide-specific modality can confound comparisons. Metadata meanings and independent biological replicates are not documented.',
 'Guide parsing accepts a simple target + 20bp ACGT sequence or explicit intergenic formats only. Original labels are preserved. Target names are not validated against a design manifest; unknown labels remain unassigned. Missing target_gene for intergenic controls is intentional. Sequence collisions are flagged; coverage is per original label. Four-guide eligibility refers to observed labels, not completeness against a library manifest.',
 'QC metrics are recomputed from raw RNA counts; percent.mt uses case-sensitive MT- gene symbols. Stored metadata agreement is in qc_metadata_validation.csv. Sparse implicit zeros are observed zeros, not missing values. Gene inventory includes every feature and duplicate/identifier flags.',
 'Knockdown: for each exact target gene match, mean raw counts/library size*10000 and detection fraction are compared with all pooled intergenic-control cells, separately before/after QC. Controls are cell-weighted, not guide-balanced. Percent reduction =100*(1-guide mean/control mean); negative values indicate higher expression. No pseudocount; zero control means or missing genes yield NA. Dot plot shows after-QC log2 ratios clipped to [-2,2]; absent/nonfinite comparisons have no dot. Guide numbers follow alphabetical original labels within target; IDs and full labels are in CSV.',
 'This is descriptive expression depletion, not causal knockdown validation or differential expression. Library-size effects, modality, guide efficacy, cell state and unequal control contributions can affect results. No statistical testing, UMAP, clustering, differential expression, or main resampling was performed.',
 sprintf('Descriptive depletion: %s/%s after-QC guide comparisons have lower normalized target means than pooled controls; median percent reduction %.1f. This does not resolve modality confounding.',sum(kd$percent_reduction[kd$stage=='after']>0,na.rm=TRUE),sum(is.finite(kd$percent_reduction[kd$stage=='after'])),median(kd$percent_reduction[kd$stage=='after'],na.rm=TRUE)),
 hallmark_note,
 'Outputs: *_inventory.csv describe structure and missingness; guide_annotation.csv is the manual review table; target_by_guide_coverage.csv and target_four_guide_eligibility.csv report coverage; guide_qc.csv and intergenic_control_coverage_qc.csv give QC; target_knockdown_descriptive.csv supports the dot plot. Three PNG plots summarize QC, guide coverage and descriptive knockdown.',
 'Only this script and audit outputs were written. The RDS MD5 was checked before/after and is unchanged. No Seurat installation is required: stored Assay5 maps are read directly with assertions, using base R and Matrix.',paste('Run:', 'Rscript scripts/02_preliminary_audit.R [optional_Hallmark_symbols.gmt]'))
writeLines(notes,file.path(out,'README.txt'));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat(sprintf('Audit complete: %s cells; %s guides; %s targets. QC retained %s cells.\nFour-guide targets with >=210 cells/guide: %s before, %s after QC.\nAmbiguous guide labels: %s. RDS unchanged.\nOutputs: %s\n',nrow(m),nrow(ann),length(targets),sum(pass),sum(elig$eligible_before_qc),sum(elig$eligible_after_qc),sum(ann$parsing_status=='ambiguous_unparsed'),out))
