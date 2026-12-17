from pathlib import Path
import io
import pandas as pd
import pypdfium2 as pdfium
from PIL import Image
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph,Table,TableStyle
from reportlab.lib import colors
R=Path(__file__).resolve().parent
T=R/'project/outputs/tables';F=R/'project/outputs/figures'
def data(n):return pd.read_csv(next(T.glob(f'table{n:02}_*')))
def rows(n,cols,query=None):
    t=data(n)
    if query:t=t.query(query)
    return [cols]+t[cols].values.tolist()
def fmt(a):
    if isinstance(a,float):
        if pd.isna(a):return '-'
        return f'{a:.2e}' if 0<abs(a)<.001 else f'{a:.4f}'
    return str(a)
def page(title,left,right,num,fig,cap,table,tc,tail):
    c.setFillColor(colors.black)
    c.setFont('Times-Bold',17);c.drawString(40,790,title)
    def para(s,x,top,w,sz=11,bold=False):
        p=Paragraph(s,ParagraphStyle('p',fontName='Times-Bold' if bold else 'Times-Roman',fontSize=sz,leading=sz*1.22,alignment=0))
        _,h=p.wrap(w,800);p.drawOn(c,x,top-h);return top-h
    y=min(para(left,40,768,244),para(right,311,768,244))-12
    im=next(F.glob('fig%02d_*'%fig))
    if im.suffix=='.pdf':
        doc=pdfium.PdfDocument(str(im));pic=doc[0].render(scale=2).to_pil().copy()
    else:pic=Image.open(im).convert('RGB')
    body=[[fmt(v) for v in r] for r in table]
    tb=Table(body,repeatRows=1)
    tb.setStyle(TableStyle([('FONTNAME',(0,0),(-1,0),'Times-Bold'),('FONTSIZE',(0,0),(-1,-1),9),('FONTNAME',(0,1),(-1,-1),'Times-Roman'),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e8eeee')),('LINEBELOW',(0,-1),(-1,-1),.45,colors.black),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f6f7f7')]),('TOPPADDING',(0,0),(-1,-1),3),('BOTTOMPADDING',(0,0),(-1,-1),3)]))
    tw,th=tb.wrap(515,700)
    if tw>515:raise ValueError((title,tw))
    maxh=min(335,y-th-187)
    scale=min(515/pic.width,maxh/pic.height)
    w,h=pic.width*scale,pic.height*scale
    c.drawImage(ImageReader(pic),(595-w)/2,y-h,w,h);y-=h+4
    y=para(f'<b>Figure {num-1}.</b> '+cap,40,y,515,10)-13
    y=para(f'<b>Table {num-1}.</b> '+tc,40,y,515,10)-5
    tb.drawOn(c,(595-tw)/2,y-th);y-=th+12
    y=para(tail,40,y,515,10.8)
    supplements={
      2:("Field completeness","source_field in ['V','J','Reference','Epitope gene']",11,['source_field','inclass_missing_raw','outclass_missing_raw']),
      3:("Sensitivity to the unit of analysis",None,9,['unit','n','anova_F','eta_squared']),
      10:("Out-only chain strata","stratum=='Gene'",24,['virus','level','size','mean','std']),
      11:("Fold-specific errors for previously unseen epitopes",None,None,None),
      12:("Study sources and instructions",None,None,None)}
    if num in supplements:
        sub,q,idx,cols=supplements[num]
        y=para(sub,40,y-13,515,12,True)-7
        if idx:
            frame=data(idx)
            if q:frame=frame.query(q)
            vals=[cols]+frame[cols].values.tolist()
        elif num==11:
            frame=data(22).query('fold>0').pivot(index='fold',columns='model',values='RMSE').reset_index()
            vals=[list(frame)]+frame.values.tolist()
        else:
            vals=None
            y=para("1. Course materials. CISC3017 Bioinformatics Project Assignment 2026, Category 2. The two supplied statistical workbooks are the inputs for all analyses.",40,y,515)-6
            y=para("2. Group analysis archive. <link href='https://github.com/anonymousfeline/cisc3017proj/tree/465c3fcafc1685f9c62b0dcaf53ee263879013f1' color='blue'>Open the version used in this report</link>. The archive contains the original data definitions, transfer analysis and published baseline results.",40,y,515)-6
            y=para("3. Reproducing the extension. From the package root, install requirements.txt, run project/04_improvement.py with the workbook directory, then run build_report.py. Tables 22-25 retain fold-level errors, subgroup counts and confidence limits at full precision.",40,y,515)
        if vals:
            st=Table([[fmt(v) for v in r] for r in vals],style=[('FONTNAME',(0,0),(-1,-1),'Times-Roman'),('FONTNAME',(0,0),(-1,0),'Times-Bold'),('FONTSIZE',(0,0),(-1,-1),9),('LINEBELOW',(0,0),(-1,0),0.5,colors.black),('TOPPADDING',(0,0),(-1,-1),2),('BOTTOMPADDING',(0,0),(-1,-1),2)])
            sw,sh=st.wrap(515,600);st.drawOn(c,(595-sw)/2,y-sh);y-=sh
    assert y>36,(title,y)
    footer(num)
def footer(n):
    c.setFont('Times-Roman',9);c.drawCentredString(297,24,str(n));c.showPage()
c=Canvas(str(R/'Category2_Final_Report.pdf'),pagesize=(595,842))
c.setTitle('Viral group, receptor chain and CDR3 length')
# Opening follows the reference's full-width title and two-column abstract/introduction.
def column(x,y,items):
    for heading,body in items:
        p=Paragraph(heading,ParagraphStyle('h',fontName='Times-Bold',fontSize=14,leading=17))
        _,h=p.wrap(243,700);p.drawOn(c,x,y-h);y-=h+7
        for segment in body.split('|'):
            p=Paragraph(segment,ParagraphStyle('b',fontName='Times-Roman',fontSize=11.5,leading=15))
            _,h=p.wrap(243,700);p.drawOn(c,x,y-h);y-=h+9
    assert y>35
c.setFont('Times-Bold',21);c.drawCentredString(297,782,'Viral group, receptor chain and CDR3 length')
c.setFont('Times-Bold',16);c.drawCentredString(297,753,'A biostatistical analysis of nested T-cell receptor datasets')
c.setFont('Times-Bold',12)
c.drawCentredString(297,726,'Liu In Hei, Cai Mingjie, TangChao, and Lin Cho Kio')
c.setFont('Times-Roman',12)
c.drawCentredString(297,709,'University of Macau')
c.setFont('Courier',10)
c.drawCentredString(297,692,'{uc42638, uc32595, uc32807, uc32541}@um.edu.mo')
column(40,667,[('Abstract','We compared CDR3 lengths across four viral epitope groups in human T-cell receptor records. The in-class sample contained 20,091 distinct receptor-epitope pairs. All reappeared in the larger course workbook. Removing them left 33,879 new pairs. Among these, the mean for CMV exceeded each other group mean by 0.109 to 0.186 amino acids. Viral group accounted for 0.15% of observed length variation.|We evaluated an additive regression, a score-adjusted virus-by-chain interaction model and an epitope random-intercept model. The mixed model slightly reduced error on new pairs, many of which involved familiar epitopes. When complete epitopes were withheld, the additive model had the lowest error. Thus an improvement on new pairs did not transfer to new epitopes.'),('1   Introduction','The complementarity-determining region 3 (CDR3) is a variable part of a T-cell receptor. Its amino-acid length is easy to measure consistently across records. We ask how much its distribution varies across the recorded viral groups and whether that variation survives adjustment for receptor chain and MHC class.')])
column(311,667,[('1.1   Study questions','First, do CMV, EBV, influenza A and SARS-CoV-2 groups differ in average CDR3 length? Second, does the same pattern hold among pairs added by the out-of-class workbook? Third, does allowing chain-specific differences and epitope-level dependence improve estimation or prediction?|These questions require different comparisons. A small p-value for a group contrast describes sampling uncertainty under the test assumptions. An effect in amino acids describes its size. Prediction error on held-out data measures how well the fitted relationship carries over.'),('1.2   Analysis design','We first reproduce the in-class analysis and its diagnostics, then re-estimate the same statistics on progressively stricter samples. Finally, we train the three candidate models on the same in-class pairs and evaluate their predictions without refitting on the test records.|Tables and Figures 1 through 8 draw on the group repository at revision 465c3fc. The extension uses the original workbooks, an explicit mixed-model likelihood and five epitope-disjoint folds. The closing section documents the contributions and run order.')])
footer(1)
page('2   Data sources and eligibility','Both course workbooks contain human receptor records with 16 aligned fields. Gene identifies the receptor chain; Epitope species identifies the viral group. The outcome is the number of amino acids after trimming whitespace and converting CDR3 strings to uppercase.','Four viral groups supply 22,683 in-class and 65,011 out-of-class rows. The main analysis retains one row per Gene, CDR3 and Epitope combination, preserving workbook order. This gives a reproducible rule when annotations vary across repeated records.',2,1,'Composition in the original exploratory analysis. The dominance of CMV motivates reporting each group size alongside its estimate.',[['Workbook','Raw rows','Four-virus rows','Retained pairs','Epitopes','Sources']]+data(10).iloc[:2][['dataset','source_rows','four_virus_rows','n_pairs','n_epitopes','n_nonmissing_references']].values.tolist(),'From workbook rows to distinct four-virus pairs. Sources count distinct nonmissing references.','The two workbooks differ in size but have nearly identical major-chain and MHC coding. Reference is missing in 551 in-class and 1,469 out-of-class rows. It is useful for auditing provenance, but requiring it for inclusion would change the population used in the established baseline.')
page('2.1   Distribution of the outcome','Lengths cluster near 14 amino acids. Comparing distributions before fitting a model gives the scale needed to interpret a tenth of an amino acid in a group average. Individual lengths are integer-valued; the group means need not be.','In the in-class sample all four groups have the same median and interquartile limits. A detectable mean difference can coexist with that agreement because the groups distribute their remaining probability differently across lengths.',3,2,'CDR3 length distributions from the exploratory analysis. The broad within-group overlap supplies context for the mean comparisons.',rows(4,['epitope_species','n','mean','sd','median','q1','q3']),'In-class length summaries after pair-level deduplication. Lengths are in amino acids.','Group sizes differ nearly fivefold. A pooled analysis therefore gives more weight to CMV observations. Each comparison below retains its group-specific sample size and uncertainty; a large sample can resolve differences much smaller than the spread among individual records.')
page('3   Baseline inference','The primary comparison uses Welch ANOVA, allowing unequal group variances. Ordinary one-way ANOVA provides the fraction of observed variance attributable to viral group. A rank-based Kruskal-Wallis test checks whether the distributions differ on a second scale.','Levene testing gives evidence of unequal variance. The ordinary and Welch tests nevertheless agree on the presence of some group difference. Their agreement does not identify which contrast produces the result, so we examine all six pairs next.',4,3,'In-class means with 95% confidence intervals. The narrow scale highlights differences in group averages.',rows(5,['test','statistic','p_value','effect_size']),'Omnibus tests and variance check. Effect sizes are eta squared for ANOVA and epsilon squared for the rank test.','The ordinary ANOVA effect size is approximately 0.00150. Thus the between-group component accounts for only about 0.15% of total variation. Changing the unit to raw records gives 0.00323; counting each TCR once gives 0.00146. The amount explained remains small under each definition.')
page('3.1   Pairwise differences','We compared each pair of viral groups using Welch differences in means. Holm adjustment controls the family of six tests within each sample. Each confidence interval describes a single contrast; the reported adjusted p-values address multiplicity.','In-class CMV differences are all below 0.2 amino acids. The CMV versus EBV contrast has the largest standardized difference among these three comparisons. Its small magnitude relative to within-group variability limits individual-level interpretation.',5,4,'In-class contrasts expressed as first group minus second group. Intervals crossing zero are compatible with either direction.',rows(17,['group1','group2','mean_diff','ci_low','ci_high','p_holm'],"dataset=='inclass'"),'All six contrasts, with unadjusted 95% intervals and Holm-adjusted p-values.','Among non-CMV groups, the estimates lie close to zero. Lack of significance here does not establish equivalence; no equivalence margin was specified. The transfer analysis asks whether contrast sizes and directions persist after removing previously observed receptor-epitope pairs.')
page('3.2   Chain and MHC adjustment','The additive regression estimates mean length from viral group, TRA/TRB chain and MHC class. CMV, TRA and MHCI define the reference combination. The coefficients express conditional mean differences on the original amino-acid scale.','HC3 standard errors address heteroscedasticity. The in-class fit explains about 4.6% of length variance, and the maximum variance inflation factor is about 1.14. Epitope-level dependence remains a separate reason for uncertainty and motivates the extension.',6,5,'In-class additive regression, showing estimates and HC3 confidence intervals.',rows(18,['contrast','estimate','se_hc3','ci_low','ci_high'],"dataset=='inclass'"),'Adjusted effects in amino acids, including the predicted reference-group mean.','TRB records are on average 0.828 amino acids longer than TRA records after adjustment. The MHCII interval extends across zero. Few records belong to MHCII, so this contrast is less precisely estimated. The common TRB coefficient averages over differences that may vary among viral groups.')
page('4   Transfer between nested samples','Every in-class four-virus pair occurs in the larger workbook. For out-only, we removed any combination found in the complete in-class workbook. The stricter analysis also removed receptors previously seen with another epitope, using Gene and CDR3 to identify a receptor.','Removing common pairs eliminates exact overlap under the primary analysis key. It leaves recurring epitopes and published studies. A familiar epitope can carry useful information for a new receptor pair; a previously unobserved epitope poses a different prediction task.',7,6,'Changes in composition relative to in-class data. Total variation sums absolute changes in category shares and divides by two.',rows(10,['dataset','n_pairs','n_unique_tcr','n_epitopes','n_nonmissing_references']),'How the exclusion rule changes the analysis population.','In out-only, 33,494 of 33,879 pairs still involve epitopes seen in the in-class four-virus sample. Removing all previously observed receptors leaves 31,593 pairs. These are progressively stricter overlap checks within a common collection; independent patient or study performance remains unknown.')
page('4.1   Re-estimation on new records','We repeated the baseline tests on each sample with the original preprocessing and model specification. This estimates the associations separately in each population. Later prediction results instead apply fixed in-class coefficients to held-out observations.','Out-only CMV mean length exceeds the three other group means by 0.109 to 0.186 amino acids. More stringent receptor exclusion shifts the EBV mean upward. It also changes two Holm decisions involving EBV, while the overall virus effect remains small.',8,8,'Pairwise differences across the main transfer populations. Changes in effect size are more informative than crossing a single significance threshold.',rows(16,['dataset','statistic','p_value','effect_size'],"test=='One-way ANOVA'"),'Ordinary ANOVA statistics and eta squared for each population.','The full out-of-class file has the smallest omnibus p-value and the largest sample size. Its effect size is nearly the same as in the other samples. This contrast illustrates why p-values alone would overstate the extent of transfer.')
page('5   Covariates and stratified analysis','The extension retains MHC class and adds an indicator for positive evidence score plus three virus-by-chain terms. Collapsing scores 1 through 3 limits the number of sparse categories. The indicator describes the recorded evidence level; it is not a causal quality correction.','We separately tabulated chain and MHC strata in out-only. Stratification shows where fitted effects have substantial support. In small strata a raw mean can be dominated by a single epitope, making its interpretation different from an adjusted regression contrast.',9,9,'Additive-model coefficients across samples, prior to adding chain interactions and epitope effects.',[['Virus','Stratum','Pairs','Mean (aa)','SD (aa)']]+data(24).query("stratum=='MHC class'")[['virus','level','size','mean','std']].values.tolist(),'Out-only length by virus and MHC stratum; full chain and MHC breakdowns are in Table 24 of the analysis package.','The stratified counts expose the imbalance behind the MHC estimate. The extended fixed-effects model allows the association between chain and length to vary by virus, while using common MHC and score coefficients across the four groups.')
page('5.1   Clustered inference and mixed modelling','For the extended fixed-effects model we calculated cluster-robust standard errors by summing residual score vectors within epitopes. We formed each virus-specific TRB minus TRA contrast from the chain coefficient and its corresponding interaction.','The mixed model adds an epitope-specific random intercept to the same fixed effects. Restricted maximum likelihood estimates the random-intercept to residual variance ratio. Predictions use the estimated offset for a training epitope and zero for an unseen epitope.',10,12,'Chain contrasts at fixed MHC class and score. Horizontal positions encode point estimates; interval limits appear below.',rows(25,['virus','TRB-TRA','low','high']),'In-class adjusted chain differences with epitope-clustered 95% Wald intervals.','The influenza A estimate is much less precise than the EBV estimate. The interval for influenza A covers zero. Clustering changes uncertainty about fixed contrasts, whereas an epitope random intercept can also change point predictions. These operations address different consequences of sharing an epitope.')
page('5.2   Held-out prediction and model comparison','Five folds held out entire epitopes. We allocated the largest epitope groups first, balancing record counts without splitting an epitope. Every in-class pair was tested once. Each model, including the mixed-model variance components, was refitted using the training folds only.','We pooled squared errors across held-out records before taking the square root. For comparison across workbooks, each candidate was fitted once to all in-class observations and then frozen. Thus within-sample fit, novel-pair prediction and novel-epitope prediction answer distinct questions.',11,10,'Cross-validated prediction error for epitopes entirely absent from each training fold.',[['Evaluation','Additive','Adjusted interaction','Random intercept']]+[[s,*data(22).query('fold==0 and sample==@s').RMSE] for s in ['In-class','Full','Out-only','TCR-disjoint']]+[['Epitope-grouped CV',*data(23).RMSE]],'RMSE in amino acids. In-class is training error; the full workbook includes those same training pairs.','On out-only, the random intercept reduces error from 1.86338 to 1.85740 aa. On held-out epitopes it gives 1.86691 aa versus 1.86131 for the additive baseline. The extra parameters and estimated offsets help most when epitopes are familiar. The differences are descriptive paired errors; no formal superiority test was performed.')
page('6   Discussion, conclusions and reproducibility','Viral group accounts for a small fraction of CDR3 length variation. Chain composition changes some adjusted comparisons. More complex modelling improves new-pair predictions slightly under shared epitopes, while the simpler baseline performs better on unseen epitopes.','Several limitations persist. Dominant epitopes influence record-weighted results, the course files share literature sources, and records from the same donor may recur. Score and reference may depend on the retained row. Generalization to independent donors or a new study requires a separately sampled cohort.',12,11,'Frozen-model comparison on out-only pairs. Absolute differences are small relative to the residual error of about 1.86 aa.',[['Contributor','Contribution for group review'],['David','Data exploration, cleaning and reproducibility'],['Member B','In-class tests, regression and baseline figures'],['Member C','Transfer, overlap exclusions and sensitivity analysis'],['Member D','Stratification, clustered and mixed models, grouped CV and synthesis']],'Role-based contribution statement; the group should confirm names and actual contributions before submission.','<b>Code and sources.</b> Course biostatistical workbooks and assignment; group repository anonymousfeline/cisc3017proj, revision 465c3fc, README and project/STEP3.md. Steps 1-3 figures and tables are reproduced from that revision. Step 4 is implemented in project/04_improvement.py. The accompanying README identifies input files, versions and run order. The grouped split uses seed 42.')
c.save()
