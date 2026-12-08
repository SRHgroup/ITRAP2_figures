# Functions for Supplementary Figure 4.
# Loaded by SupplementaryFigure4.R into the same environment as the panel code.

source(file.path(project_root, 'supplementary_figure45_helpers.R'), local = TRUE)

supp4_add <- function(name,x,description,panel){
  stem<-paste0('SupplementaryFigure4_',name)
  supp4_tables[[stem]] <<- as.data.frame(x,stringsAsFactors=FALSE)
  supp4_descriptions[stem] <<- description;supp4_panels[stem] <<- panel
}

supp4_venns <- function(panel,cohort){
  plots<-list();regions<-list();members<-list()
  for(pep in c('all','GILGFVFTL','KLGGALQAK')){
    pairs <- if(pep=='all') {if(cohort=='all')supp4_overall_all else supp4_overall_three} else {if(cohort=='all')supp4_all else supp4_three}
    m<-supp45_membership(pairs,pep)
    sets<-lapply(c('ICON','ITRAP1','ITRAP2'),function(nm)m$pair_key[m[[nm]]]);names(sets)<-c('ICON','ITRAP1','ITRAP2')
    p<-ggvenn::ggvenn(sets,fill_color=c('blue','yellow','green'),stroke_size=.6,set_name_size=4,text_size=3.5)+
      ggtitle(if(pep=='all')'All peptides' else pep)+
      labs(subtitle=if(cohort=='all')'All clone sizes' else 'Clones with >=3 GEMs')+theme(plot.title=element_text(hjust=.5),plot.subtitle=element_text(hjust=.5))
    plots[[pep]]<-p;members[[pep]]<-mutate(m,panel=panel)
    regions[[pep]]<-m %>% count(peptide_panel,region,name='n_pairs') %>% mutate(panel=panel,union_size=nrow(m),percent=100*n_pairs/union_size)
  }
  combined<-patchwork::wrap_plots(plots,nrow=1)
  supp45_save(function()print(combined),paste0('supplementary_figure4_',panel),supp4_setup$output,12,4)
  supp4_add(paste0(panel,'_Venn_membership'),bind_rows(members),'Explicit membership of every Venn set, including panel-specific assignment recipe.',panel)
  supp4_add(paste0(panel,'_Venn_regions'),bind_rows(regions),'Calculated disjoint-region counts, union denominator and percentages.',panel)
  combined
}

supp4_scatter<-function(x,title){
  plot_data<-filter(x,comparison!='overall')
  ggplot(plot_data,aes(entropy,ratio,colour=comparison,size=unique_pairs))+
    geom_point(position=position_jitter(width=.02,height=.02,seed=123),alpha=.85)+
    ggrepel::geom_text_repel(data=filter(plot_data,ratio>.2|entropy>1.5),aes(label=peptide),size=3,seed=123,max.overlaps=100)+
    scale_colour_manual(values=c('ITRAP1-ICON'='#F8766D','ITRAP1-ITRAP2'='#00BA38','ITRAP2-ICON'='#619CFF'))+
    theme_classic()+labs(title=title,x='Entropy',y='Pairwise intersection / three-method union',colour=NULL,size='Distinct pairs')
}

