# Alignment files of Easel's tests, and what the tests expect. Extracted from the functions
# `utest_write_*` and `write_test_msas` of `esl_msafile_*.c`, and from `esl_msa_testfiles/`.
# For SELEX, what is expected is what HMMER 3.4 does, which the manifest there does not match.

# runic: off

# files that must be read
const GOOD = [
(name="stockholm good 1", format="stockholm", abc=:amino, nseq=7, alen=38, text="""
# STOCKHOLM 1.0
#
# This is an example of a Stockholm multiple sequence alignment
# file. It is deliberately designed to be weird, to exercise many of the
# features of Stockholm format, in order to test a parser.
#
#=GF ID   14-3-3
#=GF AC   PF00244
#=GF DE   14-3-3 proteins
#=GF AU   Finn RD
#=GF AL   Clustalw
#=GF SE   Prosite
#=GF GA   25 25
#=GF TC   35.40 35.40
#=GF NC   8.80 8.80
#=GF BM   hmmbuild -f HMM SEED
#=GF BM   hmmcalibrate --seed 0 HMM
#=GF RN   [1]
#=GF RM   95327195
#=GF RT   Structure of a 14-3-3 protein and implications for
#=GF RT   coordination of multiple signalling pathways.\x20
#=GF RA   Xiao B, Smerdon SJ, Jones DH, Dodson GG, Soneji Y, Aitken
#=GF RA   A, Gamblin SJ;\x20
#=GF RL   Nature 1995;376:188-191.
#=GF RN   [2]
#=GF RM   95327196
#=GF RT   Crystal structure of the zeta isoform of the 14-3-3
#=GF RT   protein.\x20
#=GF RA   Liu D, Bienkowska J, Petosa C, Collier RJ, Fu H, Liddington
#=GF RA   R;\x20
#=GF RL   Nature 1995;376:191-194.
#=GF DR   PROSITE; PDOC00633;
#=GF DR   SMART; 14_3_3;
#=GF DR   PRINTS; PR00305;
#=GF SQ   119
\t
#=GS 1431_ENTHI/4-239 WT  0.42
#=GS seq1             WT  0.40
#=GS seq2             WT  0.41
#=GS seq3             WT  0.43
#=GS seq4             WT  0.44
#=GS seq5             WT  0.45
#=GS seq6             WT  0.46

#=GS seq4             AC  PF00001
#=GS seq4             DE  A description of seq4.

#=GS seq1             NEWTAG  foo
#=GS seq2             NEWTAG  bar
#=GS seq3             NEWTAG  baz \x20

#=GS seq3             TAG2    foo2
#=GS seq4             TAG2    foo3
#=GS seq5             TAG2    foo4

#=GC SS_cons                 xxxxxxxxxxxxxxxxxxx
#=GC SA_cons                 xxxxxxxxxxxxxxxxxxx \x20
#=GC New_long_tag_thingie    xxxxxxxxxxxxxxxxxxx
1431_ENTHI/4-239             ACDEFGHKLMNPQRSTVWY            \x20
#=GR seq1 SS                 ................... \x20
#=GR seq1 SA                 0000000000000000000
seq1                         ACDEFGHKLMNPQRSTVWY
seq2                         ACDEFGHKLMNPQRSTVWY
#=GR seq3 PP                 0000000000000000000 \x20
seq3                         ACDEFGHKLMNPQRSTVWY
seq4                         ACDEFGHKLMNPQRSTVWY
seq5                         ACDEFGHKLMNPQRSTVWY
seq6                         ACDEFGHKLMNPQRSTVWY
#=GR seq6 SS                 ...................
#=GR seq6 SA                 9999999999999999999
#=GR seq6 Invented_tag       *******************
#=GR seq6 Another_tag        -------------------
#=GC PP_cons                 ******************* \x20
   \x20
 \x20
#=GC SS_cons                 xxxxxxxxxxxxxxxxxxx
#=GC SA_cons                 xxxxxxxxxxxxxxxxxxx
#=GC New_long_tag_thingie    xxxxxxxxxxxxxxxxxxx   \x20
1431_ENTHI/4-239             ACDEFGHKLMNPQRSTVWY  \x20
#=GR seq1 SS                 ...................
#=GR seq1 SA                 0000000000000000000
seq1                         ACDEFGHKLMNPQRSTVWY
seq2                         ACDEFGHKLMNPQRSTVWY       \x20
#=GR seq3 PP                 0000000000000000000 \x20
seq3                         ACDEFGHKLMNPQRSTVWY
seq4                         ACDEFGHKLMNPQRSTVWY
seq5                         ACDEFGHKLMNPQRSTVWY
seq6                         ACDEFGHKLMNPQRSTVWY
#=GR seq6 SS                 ...................
#=GR seq6 SA                 9999999999999999999
#=GR seq6 Invented_tag       *******************\x20
#=GR seq6 Another_tag        -------------------
#=GC PP_cons                 ******************* \x20

#
# And here's some trailing comments, just to
# try to confuse a parser.
#

//
"""),
(name="a2m good 1", format="a2m", abc=:amino, nseq=4, alen=165, text="""
>MYG_PHYCA
VLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASED
LKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHP
GDFGADAQGAMNKALELFRKDIAAKYKELGYQG
>GLB5_PETMA
pivdtgsvApLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT
ADQLKKSADVRWHAERIINAVNDAVASMDDtekMSMKLRDLSGKHAKSFQVDPQYFKVLA
AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------
>HBB_HUMAN
VhLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNP
KVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHF
GKEFTPPVQAAYQKVVAGVANALAHKYH------
>HBA_HUMAN
VLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF------DLSHGSAQ
VKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLP
AEFTPAVHASLDKFLASVSTVLTSKYR------
"""),
(name="a2m good 2", format="a2m", abc=:rna, nseq=5, alen=73, text="""
>tRNA2
UCCGAUAUAGUGUAACGGCUAUCACAUCACGCUUUCACCGUGGAGACCGGGGUUCGACUC
CCCGUAUCGGAG
>tRNA3
UCCGUGAUAGUUUAAUGGUCAGAAUGG-GCGCUUGUCGCGUGCcAGAUCGGGGUUCAAUU
CCCCGUCGCGGAG
>tRNA5
GGGCACAUGGCGCAGUUGGUAGCGCGCUUCCCUUGCAAGGAAGaGGUCAUCGGUUCGAUU
CCGGUUGCGUCCA
>tRNA1
GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGaGGUCCUGUGUUCGAUC
CACAGAAUUCGCA
>tRNA4
GCUCGUAUGGCGCAGUGG-UAGCGCAGCAGAUUGCAAAUCUGUuGGUCCUUAGUUCGAUC
CUGAGUGCGAGCU
"""),
(name="afa good 1", format="afa", abc=:amino, nseq=4, alen=165, text="""
   \r
>   MYG_PHYCA   description   \r
--------V-LSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKT\r
EAEMKASEDLKKHGVTVLTALGAILKKKGH---HEABJZOUX*SHATKHKIPIKYLEFIS  \r
EAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG\r
   \r
>GLB5_PETMA\r
PIVDTGSVAPLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT\r
ADQLKKSADVRWHAERIINAVNDAVASMDDTEKMSMKLRDLSGKHAKSFQVDPQYFKVLA\r
AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------\r
>HBB_HUMAN\r
--------VHLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLST\r
PDAVMGNPKVKAHGKKVLGAFSDGLAHLDN---LKGTFATLSELHCDKLHVDPENFRLLG\r
NVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH------\r
>HBA_HUMAN\r
--------V-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-----\r
-DLSHGSAQVKGHGKKVADALTNAVAHVDD---MPNALSALSDLHAHKLRVDPVNFKLLS\r
HCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------\r
   \r
"""),
(name="clustal good 1", format="clustallike", abc=:amino, nseq=4, alen=165, text="""
MUSCLE (3.7) multiple sequence alignment


MYG_PHYCA       --------V-LSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKT
GLB5_PETMA      PIVDTGSVAPLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT
HBB_HUMAN       --------VHLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLST
HBA_HUMAN       --------V-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-----
                        . *:  :.  :   *. *       * : * .::   * :   *  *    \x20

MYG_PHYCA       EAEMKASEDLKKHGVTVLTALGAILKKKGH---HEAELKPLAQSHATKHKIPIKYLEFIS
GLB5_PETMA      ADQLKKSADVRWHAERIINAVNDAVASMDDTEKMSMKLRDLSGKHAKSFQVDPQYFKVLA
HBB_HUMAN       PDAVMGNPKVKAHGKKVLGAFSDGLAHLDN---LKGTFATLSELHCDKLHVDPENFRLLG
HBA_HUMAN       -DLSHGSAQVKGHGKKVADALTNAVAHVDD---MPNALSALSDLHAHKLRVDPVNFKLLS
                                                                           \x20

MYG_PHYCA       EAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG
GLB5_PETMA      AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------
HBB_HUMAN       NVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH------
HBA_HUMAN       HCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------
                  :          :  .   .. :* :  .   :   *      \x20

"""),
(name="clustal good 2", format="clustal", abc=:rna, nseq=5, alen=73, text="""
CLUSTAL W (1.81) multiple sequence alignment

tRNA2           UCCGAUAUAGUGUAACGGCUAUCACAUCACGCUUUCACCGUGG-AGACCGGGGUUCGACU
tRNA3           UCCGUGAUAGUUUAAUGGUCAGAAUGG-GCGCUUGUCGCGUGCCAGAUCGGGGUUCAAUU
tRNA5           GGGCACAUGGCGCAGUUGGUAGCGCGCUUCCCUUGCAAGGAAGAGGUCAUCGGUUCGAUU
tRNA1           GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUC
tRNA4           GCUCGUAUGGCGCAGUGG-UAGCGCAGCAGAUUGCAAAUCUGUUGGUCCUUAGUUCGAUC
                       * *   *   *  *           *            *      **** * \x20

tRNA2           CCCCGUAUCGGAG
tRNA3           CCCCGUCGCGGAG
tRNA5           CCGGUUGCGUCCA
tRNA1           CACAGAAUUCGCA
tRNA4           CUGAGUGCGAGCU
                *           \x20
"""),
(name="clustal good 3", format="clustal", abc=:amino, nseq=4, alen=100, text="""
CLUSTAL 2.1 multiple sequence alignment

gi|85091828|ref|XP_959093.1|        MSDFTSKVKVLRDGQKPEFPSN----ANTLEYAQSLDAQDELRHFRNEFI 46
gi|70993990|ref|XP_751842.1|        ----MSTNGTLS---KPEFPAN----AASKEYAASLDAADPFAGFREKFI 39
gi|71001376|ref|XP_755369.1|        ---MGSRLHVQVIHGGPPLPYKDDIRAFGKEYAEQLDAQDPLRRFRDEFI 47
gi|71744026|ref|XP_803513.1|        -----------------------------------MDRNDPLQVHRDAFN 15
                                                                                 :  :\x20

gi|85091828|ref|XP_959093.1|        IPTRASLKKKALDGI--------------IPGTQANGTTTSTDADTPCIY 82
gi|70993990|ref|XP_751842.1|        IPSKANIASTKLA----------------KPGLSSE----------PCIY 63
gi|71001376|ref|XP_755369.1|        IPSKKDLKRKTLFPNDGMYSCGHPICFANTSCACVHAAETEETSDEKCIY 97
gi|71744026|ref|XP_803513.1|        IPKRRDGS--------------------------------------DHVY 27
                                                                                     *
"""),
(name="psiblast good 1", format="psiblast", abc=:amino, nseq=4, alen=165, text="""
MYG_PHYCA   --------V-LSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKT
GLB5_PETMA  pivdtgsvApLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT
HBB_HUMAN   --------VhLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLST
HBA_HUMAN   --------V-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-----

MYG_PHYCA   EAEMKASEDLKKHGVTVLTALGAILKKKGH---HEAELKPLAQSHATKHKIPIKYLEFIS
GLB5_PETMA  ADQLKKSADVRWHAERIINAVNDAVASMDDtekMSMKLRDLSGKHAKSFQVDPQYFKVLA
HBB_HUMAN   PDAVMGNPKVKAHGKKVLGAFSDGLAHLDN---LKGTFATLSELHCDKLHVDPENFRLLG
HBA_HUMAN   -DLSHGSAQVKGHGKKVADALTNAVAHVDD---MPNALSALSDLHAHKLRVDPVNFKLLS

MYG_PHYCA   EAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG
GLB5_PETMA  AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------
HBB_HUMAN   NVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH------
HBA_HUMAN   HCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------
"""),
(name="psiblast good 2", format="psiblast", abc=:rna, nseq=5, alen=73, text="""
tRNA2  UCCGAUAUAGUGUAACGGCUAUCACAUCACGCUUUCACCGUGG-AGACCGGGGUUCGACU
tRNA3  UCCGUGAUAGUUUAAUGGUCAGAAUGG-GCGCUUGUCGCGUGCcAGAUCGGGGUUCAAUU
tRNA5  GGGCACAUGGCGCAGUUGGUAGCGCGCUUCCCUUGCAAGGAAGaGGUCAUCGGUUCGAUU
tRNA1  GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGaGGUCCUGUGUUCGAUC
tRNA4  GCUCGUAUGGCGCAGUGG-UAGCGCAGCAGAUUGCAAAUCUGUuGGUCCUUAGUUCGAUC

tRNA2  CCCCGUAUCGGAG
tRNA3  CCCCGUCGCGGAG
tRNA5  CCGGUUGCGUCCA
tRNA1  CACAGAAUUCGCA
tRNA4  CUGAGUGCGAGCU
"""),
(name="selex good 1", format="selex", abc=:amino, nseq=5, alen=20, text="""
seq1 ACDEFGHIKLMNPQRSTVWY
seq2 ACDEFGHIKLMNPQRSTVWY
seq3 ACDEFGHIKLMNPQRSTVWY
seq4 ACDEFGHIKLMNPQRSTVWY
seq5 ACDEFGHIKLMNPQRSTVWY
"""),
(name="selex good 2", format="selex", abc=:amino, nseq=5, alen=40, text="""
# DOS format (\\r\\n), and doesn't end in a newline.\r
# \r
#=RF xxxxxxxxxxxxxxxxxxxx\r
#=CS xxxxxxxxxxxxxxxxxxxx\r
seq1 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq2 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq3 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq4 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq5 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
\r
#=RF xxxxxxxxxxxxxxxxxxxx\r
#=CS xxxxxxxxxxxxxxxxxxxx\r
seq1 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq2 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq3 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq4 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq5 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx"""),
(name="selex good 3", format="selex", abc=:amino, nseq=7, alen=52, text="""

#=CS
#=RF
seq1 ACDEFGHIKLMNPQRSTVWY
long_name GHIKLMNPQRSTVWY
blank_seq_all_gaps\x20
seq2 ACDEF---KLMNPQRSTVWY
seq3 ACDEF...KLMNPQRSTVWY
# embedded comments ok
seq4 ACDEFGHIKLMNPQRSTVWY
 seq5 CDEFGHIKLMNPQRSTVWY
#=SS\x20
#=SA



#=CS
#=RF
seq1 ACDEFGHIKLMNPQRSTVWY
long_name GHIKLMNPQRSTVWY
blank_seq_all_gaps\x20
seq2 ACDEFGHIKLMNPQRSTVWY
seq3 ACDEFGHIKLMNPQRSTVWY
seq4 ACDEFGHIKLMNPQRSTVWY
seq5 ACDEFGHIKLMNPQRSTVWY
#=SS\x20
#=SA
"""),
(name="selex good 4", format="selex", abc=:rna, nseq=11, alen=31, text="""
# A complicated SELEX example


#=RF        xxxxxxx xxxx xxxxxx
#=CS        >>>>+>> ^^^^ <<<<<<
28    gGAGUAAGAUAGC AUCA GCAUCUUGUUCC
#=SS  +++++>>>>>+>> ^^^^ <<<<<<<+++++
longname    GUUCACC AUCA GGGGAc
#=SS        >>>>+>> ^^^^ <<<<<<
2     AUGGAUGCGCACC AUCA GGGCGUaucuau
3           GAUCACC AUCA GGGauc
4           GGUCACC AUCA GGGauc
5           GGACACC AUCA GGGucu
6              CACC AUCA GGG
7           GAUCACC AUCA GGGauc
8            CUCACC AUCA GGGGG
9           AUGCACC AUCA GGGCAU
10           CUCACC AUCA GGGGG
"""),
(name="phylip good 1", format="phylip", abc=:dna, nseq=5, alen=42, text="""
  5    42
Turkey    AAGCTNGGGC ATTTCAGGGT
Salmo gairAAGCCTTGGC AGTGCAGGGT
H. SapiensACCGGTTGGC CGTTCAGGGT
Chimp     AAACCCTTGC CGTTACGCTT
Gorilla   AAACCCTTGC CGGTACGCTT

GAGCCCGGGC AATACAGGGT AT
GAGCCGTGGC CGGGCACGGT AT
ACAGGTTGGC CGTTCAGGGT AA
AAACCGAGGC CGGGACACTC AT
AAACCATTGC CGGTACGCTT AA
"""),
(name="phylip good 2", format="phylip", abc=:dna, nseq=7, alen=50, text="""
7 50\x20
thermotogaATGGCGAAGGAAAAATTTGTGAGAACAAAACCGCATGTTAACGTTGGAAC
TthermophiATGGCGAAGGGCGAGTTTGTTCGGACGAAGCCTCACGTGAACGTGGGGAC \x20
TaquaticusATGGCGAAGGGCGAGTTTATCCGGACGAAGCCCCACGTGAACGTGGGGAC\x20
deinonema-ATGGCTAAGGGAACGTTTGAACGCACCAAACCCCACGTGAACGTGGGCAC \x20
ChlamydiaBATGTCAAAAGAAACTTTTCAACGTAATAAGCCTCATATCAACATAGGGGC\x20
flexistipsATGTCCAAGCAAAAGTACGAAAGGAAGAAACCTCACGTAAACGTAGGCAC\x20
borrelia-bATGGCAAAAGAAGTTTTTCAAAGAACAAAGCCGCACATGAATGTTGGAAC\x20
"""),
(name="phylip good 3", format="phylip", abc=:amino, nseq=3, alen=384, text="""
 3 384
CYS1_DICDI   -----MKVIL LFVLAVFTVF VSS------- --------RG IPPEEQ---- --------SQ\x20
ALEU_HORVU   MAHARVLLLA LAVLATAAVA VASSSSFADS NPIRPVTDRA ASTLESAVLG ALGRTRHALR\x20
CATH_HUMAN   ------MWAT LPLLCAGAWL LGV------- -PVCGAAELS VNSLEK---- --------FH\x20

             FLEFQDKFNK KY-SHEEYLE RFEIFKSNLG KIEELNLIAI NHKADTKFGV NKFADLSSDE\x20
             FARFAVRYGK SYESAAEVRR RFRIFSESLE EVRSTN---- RKGLPYRLGI NRFSDMSWEE\x20
             FKSWMSKHRK TY-STEEYHH RLQTFASNWR KINAHN---- NGNHTFKMAL NQFSDMSFAE\x20

             FKNYYLNNKE AIFTDDLPVA DYLDDEFINS IPTAFDWRTR G-AVTPVKNQ GQCGSCWSFS\x20
             FQATRL-GAA QTCSATLAGN HLMRDA--AA LPETKDWRED G-IVSPVKNQ AHCGSCWTFS\x20
             IKHKYLWSEP QNCSAT--KS NYLRGT--GP YPPSVDWRKK GNFVSPVKNQ GACGSCWTFS\x20

             TTGNVEGQHF ISQNKLVSLS EQNLVDCDHE CMEYEGEEAC DEGCNGGLQP NAYNYIIKNG\x20
             TTGALEAAYT QATGKNISLS EQQLVDCAGG FNNF------ --GCNGGLPS QAFEYIKYNG\x20
             TTGALESAIA IATGKMLSLA EQQLVDCAQD FNNY------ --GCQGGLPS QAFEYILYNK\x20

             GIQTESSYPY TAETGTQCNF NSANIGAKIS NFTMIP-KNE TVMAGYIVST GPLAIAADAV\x20
             GIDTEESYPY KGVNGV-CHY KAENAAVQVL DSVNITLNAE DELKNAVGLV RPVSVAFQVI\x20
             GIMGEDTYPY QGKDGY-CKF QPGKAIGFVK DVANITIYDE EAMVEAVALY NPVSFAFEVT\x20

             E-WQFYIGGV F-DIPCN--P NSLDHGILIV GYSAKNTIFR KNMPYWIVKN SWGADWGEQG\x20
             DGFRQYKSGV YTSDHCGTTP DDVNHAVLAV GYGVENGV-- ---PYWLIKN SWGADWGDNG\x20
             QDFMMYRTGI YSSTSCHKTP DKVNHAVLAV GYGEKNGI-- ---PYWIVKN SWGPQWGMNG\x20

             YIYLRRGKNT CGVSNFVSTS II--\x20
             YFKMEMGKNM CAIATCASYP VVAA\x20
             YFLIERGKNM CGLAACASYP IPLV
"""),
(name="phylip good 4", format="phylips", abc=:dna, nseq=5, alen=42, text="""
  5    42
Turkey    AAGCTNGGGC ATTTCAGGGT
GAGCCCGGGC AATACAGGGT AT
Salmo gairAAGCCTTGGC AGTGCAGGGT
GAGCCGTGGC CGGGCACGGT AT
H. SapiensACCGGTTGGC CGTTCAGGGT
ACAGGTTGGC CGTTCAGGGT AA
Chimp     AAACCCTTGC CGTTACGCTT
AAACCGAGGC CGGGACACTC AT
Gorilla   AAACCCTTGC CGGTACGCTT
AAACCATTGC CGGTACGCTT AA
"""),
(name="phylip good 5", format="phylips", abc=:amino, nseq=3, alen=384, text="""
 3 384
CYS1_DICDI-----MKVILLFVLAVFTVFVSS---------------RGIPPEEQ------------SQFLEFQDKFNKKY-SHEEY
LERFEIFKSNLGKIEELNLIAINHKADTKFGVNKFADLSSDEFKNYYLNNKEAIFTDDLPVADYLDDEFINSIPTAFDWRTRG-AVTP
VKNQGQCGSCWSFSTTGNVEGQHFISQNKLVSLSEQNLVDCDHECMEYEGEEACDEGCNGGLQPNAYNYIIKNGGIQTESSYPYTAET
GTQCNFNSANIGAKISNFTMIP-KNETVMAGYIVSTGPLAIAADAVE-WQFYIGGVF-DIPCN--PNSLDHGILIVGYSAKNTIFRKN
MPYWIVKNSWGADWGEQGYIYLRRGKNTCGVSNFVSTSII--

ALEU_HORVUMAHARVLLLALAVLATAAVAVASSSSFADSNPIRPVTDRAASTLESAVLGALGRTRHALRFARFAVRYGKSYESAAEVR
RRFRIFSESLEEVRSTN----RKGLPYRLGINRFSDMSWEEFQATRL-GAAQTCSATLAGNHLMRDA--AALPETKDWREDG-IVSPVK
NQAHCGSCWTFSTTGALEAAYTQATGKNISLSEQQLVDCAGGFNNF--------GCNGGLPSQAFEYIKYNGGIDTEESYPYKGVNGV-
CHYKAENAAVQVLDSVNITLNAEDELKNAVGLVRPVSVAFQVIDGFRQYKSGVYTSDHCGTTPDDVNHAVLAVGYGVENGV-----PYW
LIKNSWGADWGDNGYFKMEMGKNMCAIATCASYPVVAA

CATH_HUMAN------MWATLPLLCAGAWLLGV--------PVCGAAELSVNSLEK------------FHFKSWMSKHRKTY-STEEYH
HRLQTFASNWRKINAHN----NGNHTFKMALNQFSDMSFAEIKHKYLWSEPQNCSAT--KSNYLRGT--GPYPPSVDWRKKGNFVSPVK
NQGACGSCWTFSTTGALESAIAIATGKMLSLAEQQLVDCAQDFNNY--------GCQGGLPSQAFEYILYNKGIMGEDTYPYQGKDGY-
CKFQPGKAIGFVKDVANITIYDEEAMVEAVALYNPVSFAFEVTQDFMMYRTGIYSSTSCHKTPDKVNHAVLAVGYGEKNGI-----PYW
IVKNSWGPQWGMNGYFLIERGKNMCGLAACASYPIPLV

"""),
(name="phylip good 6", format="phylip", abc=:dna, nseq=5, alen=42, text="""
  5    42
Turkey    xxAAGCTNGGGC ATTTCAGGGT
Salmo gairxxAAGCCTTGGC AGTGCAGGGT
H. SapiensxxACCGGTTGGC CGTTCAGGGT
Chimp     xxAAACCCTTGC CGTTACGCTT
Gorilla   xxAAACCCTTGC CGGTACGCTT

GAGCCCGGGC AATACAGGGT AT
GAGCCGTGGC CGGGCACGGT AT
ACAGGTTGGC CGTTCAGGGT AA
AAACCGAGGC CGGGACACTC AT
AAACCATTGC CGGTACGCTT AA
"""),
(name="phylip good 7", format="phylips", abc=:dna, nseq=5, alen=42, text="""
  5    42
Turkey    xxAAGCTNGGGC ATTTCAGGGT
GAGCCCGGGC AATACAGGGT AT

Salmo gairxxAAGCCTTGGC AGTGCAGGGT
GAGCCGTGGC CGGGCACGGT AT

H. SapiensxxACCGGTTGGC CGTTCAGGGT
ACAGGTTGGC CGTTCAGGGT AA

Chimp     xxAAACCCTTGC CGTTACGCTT
AAACCGAGGC CGGGACACTC AT

Gorilla   xxAAACCCTTGC CGGTACGCTT
AAACCATTGC CGGTACGCTT AA
"""),
(name="afa.good.1", format="afa", abc=:amino, nseq=4, alen=165, text="""
>MYG_PHYCA
--------V-LSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKT
EAEMKASEDLKKHGVTVLTALGAILKKKGH---HEAELKPLAQSHATKHKIPIKYLEFIS
EAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG
>GLB5_PETMA
PIVDTGSVAPLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT
ADQLKKSADVRWHAERIINAVNDAVASMDDTEKMSMKLRDLSGKHAKSFQVDPQYFKVLA
AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------
>HBB_HUMAN
--------VHLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLST
PDAVMGNPKVKAHGKKVLGAFSDGLAHLDN---LKGTFATLSELHCDKLHVDPENFRLLG
NVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH------
>HBA_HUMAN
--------V-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-----
-DLSHGSAQVKGHGKKVADALTNAVAHVDD---MPNALSALSDLHAHKLRVDPVNFKLLS
HCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------
"""),
(name="afa.good.2", format="afa", abc=:rna, nseq=5, alen=73, text="""
>tRNA2
UCCGAUAUAGUGUAACGGCUAUCACAUCACGCUUUCACCGUGG-AGACCGGGGUUCGACU
CCCCGUAUCGGAG
>tRNA3
UCCGUGAUAGUUUAAUGGUCAGAAUGG-GCGCUUGUCGCGUGCCAGAUCGGGGUUCAAUU
CCCCGUCGCGGAG
>tRNA5
GGGCACAUGGCGCAGUUGGUAGCGCGCUUCCCUUGCAAGGAAGAGGUCAUCGGUUCGAUU
CCGGUUGCGUCCA
>tRNA1
GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUC
CACAGAAUUCGCA
>tRNA4
GCUCGUAUGGCGCAGUGG-UAGCGCAGCAGAUUGCAAAUCUGUUGGUCCUUAGUUCGAUC
CUGAGUGCGAGCU
"""),
(name="afa.good.3", format="afa", abc=:amino, nseq=6, alen=128, text="""
>7295730___KOG0003
mqifvktltgktitlevepsdtienvkakiqdkegippdqqrlifagkql
edgrtlsdyniqkestlhlvlrlrggiiepslrilaqkyncdkmicrkcy
arlhpratncrkkkcghtnnlrpkkklk
>Hs4507761___KOG0003
mqifvktltgktitlevepsdtienvkakiqdkegippdqqrlifagkql
edgrtlsdyniqkestlhlvlrlrggiiepslrqlaqkyncdkmicrkcy
arlhpravncrkkkcghtnnlrpkkkvk
>At3g52590___KOG0003
mqifvktltgktitlevessdtidnvkakiqdkegippdqqrlifagkql
edgrtladyniqkestlhlvlrlrggiiepslmmlarkynqdkmicrkcy
arlhpravncrkkkcghsnqlrpkkkik
>CE15495___KOG0003
mqifvktltgktitleveasdtienvkakiqdkegippdqqrlifagkql
edgrtlsdyniqkestlhlvlrlrggiiepslrqlaqkyncdkqicrkcy
arlpprasncrkkkcghsselrikkklk
>SPAC1805.12c___KOG0003
mqifvktltgktitlevessdtidnvkskiqdkegippdqqrlifagkql
edgrtlsdyniqkestlhlvlrlrggiiepslkalaskyncekqicrkcy
arlppratncrkkkcghtnqlrpkkklk
>YIL148w___KOG0003
mqifvktltgktitlevessdtidnvkskiqdkegippdqqrlifagkql
edgrtlsdyniqkestlhlvlrlrggiiepslkalaskyncdksvcrkcy
arlppratncrkrkcghtnqlrpkkklk
"""),
(name="clustal.good.1", format="clustallike", abc=:amino, nseq=4, alen=165, text="""
MUSCLE (3.7) multiple sequence alignment


MYG_PHYCA       --------V-LSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKT
GLB5_PETMA      PIVDTGSVAPLSAAEKTKIRSAWAPVYSTYETSGVDILVKFFTSTPAAQEFFPKFKGLTT
HBB_HUMAN       --------VHLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLST
HBA_HUMAN       --------V-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-----
                        . *:  :.  :   *. *       * : * .::   * :   *  *    \x20

MYG_PHYCA       EAEMKASEDLKKHGVTVLTALGAILKKKGH---HEAELKPLAQSHATKHKIPIKYLEFIS
GLB5_PETMA      ADQLKKSADVRWHAERIINAVNDAVASMDDTEKMSMKLRDLSGKHAKSFQVDPQYFKVLA
HBB_HUMAN       PDAVMGNPKVKAHGKKVLGAFSDGLAHLDN---LKGTFATLSELHCDKLHVDPENFRLLG
HBA_HUMAN       -DLSHGSAQVKGHGKKVADALTNAVAHVDD---MPNALSALSDLHAHKLRVDPVNFKLLS
                      . .:. *.  :  *.   :   .        :  *:  *. . .:    : .:.

MYG_PHYCA       EAIIHVLHSRHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG
GLB5_PETMA      AVI---------ADTVAAGDAGFEKLMSMICILLRSAY-------
HBB_HUMAN       NVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH------
HBA_HUMAN       HCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------
                  :          :  .   .. :* :  .   :   *      \x20
"""),
(name="selex.good.2", format="selex", abc=:amino, nseq=5, alen=40, text="""
# DOS format (\\r\\n), and doesn't end in a newline.\r
# \r
#=RF xxxxxxxxxxxxxxxxxxxx\r
#=CS xxxxxxxxxxxxxxxxxxxx\r
seq1 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq2 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq3 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq4 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq5 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
\r
#=RF xxxxxxxxxxxxxxxxxxxx\r
#=CS xxxxxxxxxxxxxxxxxxxx\r
seq1 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq2 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq3 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq4 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx\r
seq5 ACDEFGHIKLMNPQRSTVWY\r
#=SS xxxxxxxxxxxxxxxxxxxx\r
#=SA xxxxxxxxxxxxxxxxxxxx"""),
(name="selex.good.3", format="selex", abc=:amino, nseq=7, alen=52, text="""

#=CS
#=RF
seq1 ACDEFGHIKLMNPQRSTVWY
long_name GHIKLMNPQRSTVWY
blank_seq_all_gaps\x20
seq2 ACDEF---KLMNPQRSTVWY
seq3 ACDEF...KLMNPQRSTVWY
# embedded comments ok
seq4 ACDEFGHIKLMNPQRSTVWY
 seq5 CDEFGHIKLMNPQRSTVWY
#=SS\x20
#=SA



#=CS
#=RF
seq1 ACDEFGHIKLMNPQRSTVWY
long_name GHIKLMNPQRSTVWY
blank_seq_all_gaps\x20
seq2 ACDEFGHIKLMNPQRSTVWY
seq3 ACDEFGHIKLMNPQRSTVWY
seq4 ACDEFGHIKLMNPQRSTVWY
seq5 ACDEFGHIKLMNPQRSTVWY
#=SS\x20
#=SA"""),
(name="selex.good.4", format="selex", abc=:rna, nseq=11, alen=31, text="""
# A complicated SELEX example
# SRE, Tue Dec  1 19:17:48 1998


#=RF        xxxxxxx xxxx xxxxxx
#=CS        >>>>+>> ^^^^ <<<<<<
28    gGAGUAAGAUAGC AUCA GCAUCUUGUUCC
#=SS  +++++>>>>>+>> ^^^^ <<<<<<<+++++
longname    GUUCACC AUCA GGGGAc
#=SS        >>>>+>> ^^^^ <<<<<<
2     AUGGAUGCGCACC AUCA GGGCGUaucuau
3           GAUCACC AUCA GGGauc
4           GGUCACC AUCA GGGauc
5           GGACACC AUCA GGGucu
6              CACC AUCA GGG
7           GAUCACC AUCA GGGauc
8            CUCACC AUCA GGGGG
9           AUGCACC AUCA GGGCAU
10           CUCACC AUCA GGGGG
"""),
(name="stockholm.good.1", format="stockholm", abc=:amino, nseq=7, alen=38, text="""
# STOCKHOLM 1.0
#
# This is an example of a Stockholm multiple sequence alignment
# file. It is deliberately designed to be weird, to exercise many of the
# features of Stockholm format, in order to test a parser.
#
#=GF ID   14-3-3
#=GF AC   PF00244
#=GF DE   14-3-3 proteins
#=GF AU   Finn RD
#=GF AL   Clustalw
#=GF SE   Prosite
#=GF GA   25 25
#=GF TC   35.40 35.40
#=GF NC   8.80 8.80
#=GF BM   hmmbuild -f HMM SEED
#=GF BM   hmmcalibrate --seed 0 HMM
#=GF RN   [1]
#=GF RM   95327195
#=GF RT   Structure of a 14-3-3 protein and implications for
#=GF RT   coordination of multiple signalling pathways.\x20
#=GF RA   Xiao B, Smerdon SJ, Jones DH, Dodson GG, Soneji Y, Aitken
#=GF RA   A, Gamblin SJ;\x20
#=GF RL   Nature 1995;376:188-191.
#=GF RN   [2]
#=GF RM   95327196
#=GF RT   Crystal structure of the zeta isoform of the 14-3-3
#=GF RT   protein.\x20
#=GF RA   Liu D, Bienkowska J, Petosa C, Collier RJ, Fu H, Liddington
#=GF RA   R;\x20
#=GF RL   Nature 1995;376:191-194.
#=GF DR   PROSITE; PDOC00633;
#=GF DR   SMART; 14_3_3;
#=GF DR   PRINTS; PR00305;
#=GF SQ   119
\t
#=GS 1431_ENTHI/4-239 WT  0.42
#=GS seq1             WT  0.40
#=GS seq2             WT  0.41
#=GS seq3             WT  0.43
#=GS seq4             WT  0.44
#=GS seq5             WT  0.45
#=GS seq6             WT  0.46

#=GS seq4             AC  PF00001
#=GS seq4             DE  A description of seq4.

#=GS seq1             NEWTAG  foo
#=GS seq2             NEWTAG  bar
#=GS seq3             NEWTAG  baz \x20

#=GS seq3             TAG2    foo2
#=GS seq4             TAG2    foo3
#=GS seq5             TAG2    foo4

#=GC SS_cons                 xxxxxxxxxxxxxxxxxxx
#=GC SA_cons                 xxxxxxxxxxxxxxxxxxx \x20
#=GC New_long_tag_thingie    xxxxxxxxxxxxxxxxxxx
1431_ENTHI/4-239             ACDEFGHKLMNPQRSTVWY            \x20
#=GR seq1 SS                 ................... \x20
#=GR seq1 SA                 0000000000000000000
seq1                         ACDEFGHKLMNPQRSTVWY
seq2                         ACDEFGHKLMNPQRSTVWY
seq3                         ACDEFGHKLMNPQRSTVWY
seq4                         ACDEFGHKLMNPQRSTVWY
seq5                         ACDEFGHKLMNPQRSTVWY
seq6                         ACDEFGHKLMNPQRSTVWY
#=GR seq6 SS                 ...................
#=GR seq6 SA                 9999999999999999999
#=GR seq6 Invented_tag       *******************
#=GR seq6 Another_tag        -------------------
   \x20
 \x20
#=GC SS_cons                 xxxxxxxxxxxxxxxxxxx
#=GC SA_cons                 xxxxxxxxxxxxxxxxxxx
#=GC New_long_tag_thingie    xxxxxxxxxxxxxxxxxxx   \x20
1431_ENTHI/4-239             ACDEFGHKLMNPQRSTVWY  \x20
#=GR seq1 SS                 ...................
#=GR seq1 SA                 0000000000000000000
seq1                         ACDEFGHKLMNPQRSTVWY
seq2                         ACDEFGHKLMNPQRSTVWY       \x20
seq3                         ACDEFGHKLMNPQRSTVWY
seq4                         ACDEFGHKLMNPQRSTVWY
seq5                         ACDEFGHKLMNPQRSTVWY
seq6                         ACDEFGHKLMNPQRSTVWY
#=GR seq6 SS                 ...................
#=GR seq6 SA                 9999999999999999999
#=GR seq6 Invented_tag       *******************\x20
#=GR seq6 Another_tag        -------------------

#
# And here's some trailing comments, just to
# try to confuse a parser.
#

//"""),
]

# files that must be rejected, and the error message
const BAD = [
(name="stockholm bad 1", format="stockholm", abc=:amino, line=1, message="missing Stockholm header", text="""
missing Stockholm header
"""),
(name="stockholm bad 2", format="stockholm", abc=:amino, line=7, message="number of seqs in block did not match number in earlier block(s)", text="""
# STOCKHOLM 1.0

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY

seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 3", format="stockholm", abc=:amino, line=7, message="number of seqs in block did not match number annotated by #=GS lines", text="""
# STOCKHOLM 1.0

#=GS seq1 FOO baz
#=GS seq2 FOO boz

seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 4", format="stockholm", abc=:amino, line=4, message="missing // terminator after MSA", text="""
# STOCKHOLM 1.0

seq1    ACDEFGHIKLMNPQRSTVWY
seq2    ACDEFGHIKLMNPQRSTVWY
"""),
(name="stockholm bad 5", format="stockholm", abc=:amino, line=4, message="no alignment data followed Stockholm header", text="""
# STOCKHOLM 1.0

# No data
//
"""),
(name="stockholm bad 6", format="stockholm", abc=:amino, line=3, message="#=GF line is missing <tag>, annotation", text="""
# STOCKHOLM 1.0

#=GF\x20

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 7", format="stockholm", abc=:amino, line=2, message="faux #=GF line", text="""
# STOCKHOLM 1.0
#=GFX tag
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 8", format="stockholm", abc=:amino, line=2, message="No name found on #=GF ID line", text="""
# STOCKHOLM 1.0
#=GF ID
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 9", format="stockholm", abc=:amino, line=2, message="#=GF ID line should have only one name (no whitespace allowed)", text="""
# STOCKHOLM 1.0
#=GF ID name with cruft
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 10", format="stockholm", abc=:amino, line=2, message="No accession found on #=GF AC line", text="""
# STOCKHOLM 1.0
#=GF AC     \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 11", format="stockholm", abc=:amino, line=2, message="#=GF AC line should have only one accession (no whitespace allowed)", text="""
# STOCKHOLM 1.0
#=GF AC accession with cruft    \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 12", format="stockholm", abc=:amino, line=2, message="Expected a real number for GA1 value on #=GF GA line", text="""
# STOCKHOLM 1.0
#=GF GA not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 13", format="stockholm", abc=:amino, line=2, message="Expected a real number for GA2 value on #=GF GA line", text="""
# STOCKHOLM 1.0
#=GF GA 10.0  not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 14", format="stockholm", abc=:amino, line=2, message="No GA threshold value found on #=GF GA line", text="""
# STOCKHOLM 1.0
#=GF GA      \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 15", format="stockholm", abc=:amino, line=2, message="Expected a real number for NC1 value on #=GF NC line", text="""
# STOCKHOLM 1.0
#=GF NC not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 16", format="stockholm", abc=:amino, line=2, message="Expected a real number for NC2 value on #=GF NC line", text="""
# STOCKHOLM 1.0
#=GF NC 10.0  not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 17", format="stockholm", abc=:amino, line=2, message="No NC threshold value found on #=GF NC line", text="""
# STOCKHOLM 1.0
#=GF NC      \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 18", format="stockholm", abc=:amino, line=2, message="Expected a real number for TC1 value on #=GF TC line", text="""
# STOCKHOLM 1.0
#=GF TC not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 19", format="stockholm", abc=:amino, line=2, message="Expected a real number for TC2 value on #=GF TC line", text="""
# STOCKHOLM 1.0
#=GF TC 10.0  not_a_number\x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 20", format="stockholm", abc=:amino, line=2, message="No TC threshold value found on #=GF TC line", text="""
# STOCKHOLM 1.0
#=GF TC      \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 21", format="stockholm", abc=:amino, line=2, message="#=GS line missing <seqname>, <tag>, annotation", text="""
# STOCKHOLM 1.0
#=GS     \x20
seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 22", format="stockholm", abc=:amino, line=2, message="#=GS line missing <tag>, annotation", text="""
# STOCKHOLM 1.0
#=GS seq1   \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 23", format="stockholm", abc=:amino, line=2, message="faux #=GS line", text="""
# STOCKHOLM 1.0
#=GSX seq1 foo  \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 24", format="stockholm", abc=:amino, line=2, message="no weight value found on #=GS <seqname> WT line", text="""
# STOCKHOLM 1.0
#=GS seq1 WT  \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 25", format="stockholm", abc=:amino, line=3, message="sequence has more than one #=GS <seqname> WT line", text="""
# STOCKHOLM 1.0
#=GS seq1 WT 2.0 \x20
#=GS seq1 WT 2.0 \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 26", format="stockholm", abc=:amino, line=2, message="#=GS <seqname> WT line should have only one field, the weight", text="""
# STOCKHOLM 1.0
#=GS seq1 WT 2.0 cruft\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 27", format="stockholm", abc=:amino, line=2, message="value on #=GS <seqname> WT line isn't a real number", text="""
# STOCKHOLM 1.0
#=GS seq1 WT cruft\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 28", format="stockholm", abc=:amino, line=2, message="no accession found on #=GS <seqname> AC line", text="""
# STOCKHOLM 1.0
#=GS seq1 AC  \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 29", format="stockholm", abc=:amino, line=3, message="sequence has more than one #=GS <seqname> AC accession line", text="""
# STOCKHOLM 1.0
#=GS seq1 AC xxxxxx \x20
#=GS seq1 AC yyyyyy \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 30", format="stockholm", abc=:amino, line=2, message="#=GS <seqname> AC line should have only one field, the accession", text="""
# STOCKHOLM 1.0
#=GS seq1 AC xxxxxx  cruft\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 31", format="stockholm", abc=:amino, line=3, message="sequence has more than one #=GS <seqname> DE accession line", text="""
# STOCKHOLM 1.0
#=GS seq1 DE a one line description\x20
#=GS seq1 DE oops, a second line\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 32", format="stockholm", abc=:amino, line=2, message="#=GC line missing <tag>, annotation", text="""
# STOCKHOLM 1.0
#=GC\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 33", format="stockholm", abc=:amino, line=2, message="faux #=GC line", text="""
# STOCKHOLM 1.0
#=GCX FOO xxxxxxxxxxxxxxxxxxxx\x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 34", format="stockholm", abc=:amino, line=2, message="#=GC line missing annotation", text="""
# STOCKHOLM 1.0
#=GC FOO \x20
seq1      ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 35", format="stockholm", abc=:amino, line=6, message="unexpected #=GC SS_cons", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC SS_cons xxxxxxxxxxxxxxxxxxxx

#=GC SS_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 36", format="stockholm", abc=:amino, line=6, message="unexpected #=GC SA_cons", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC SA_cons xxxxxxxxxxxxxxxxxxxx

#=GC SA_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 37", format="stockholm", abc=:amino, line=6, message="unexpected #=GC PP_cons", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC PP_cons xxxxxxxxxxxxxxxxxxxx

#=GC PP_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 38", format="stockholm", abc=:amino, line=6, message="unexpected #=GC RF", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC RF      xxxxxxxxxxxxxxxxxxxx

#=GC RF      xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 39", format="stockholm", abc=:amino, line=6, message="unexpected #=GC line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC XX      xxxxxxxxxxxxxxxxxxxx

#=GC XX      xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 40", format="stockholm", abc=:amino, line=5, message="more than one #=GC SS_cons line in block", text="""
# STOCKHOLM 1.0
#=GC SS_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC SS_cons xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 41", format="stockholm", abc=:amino, line=5, message="more than one #=GC SA_cons line in block", text="""
# STOCKHOLM 1.0
#=GC SA_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC SA_cons xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 42", format="stockholm", abc=:amino, line=5, message="more than one #=GC PP_cons line in block", text="""
# STOCKHOLM 1.0
#=GC PP_cons xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC PP_cons xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 43", format="stockholm", abc=:amino, line=5, message="more than one #=GC RF line in block", text="""
# STOCKHOLM 1.0
#=GC RF      xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC RF      xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 44", format="stockholm", abc=:amino, line=5, message="more than one #=GC XX line in block", text="""
# STOCKHOLM 1.0
#=GC XX      xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC XX      xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 45", format="stockholm", abc=:amino, line=4, message="unexpected # of aligned annotation in #=GC XX line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GC XX        xxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 46", format="stockholm", abc=:amino, line=3, message="#=GR line missing <seqname>, <tag>, annotation", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR\x20
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 47", format="stockholm", abc=:amino, line=3, message="#=GR line missing <tag>, annotation", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 \x20
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 48", format="stockholm", abc=:amino, line=3, message="faux #=GR line", text="""
# STOCKHOLM 1.0
seq1          ACDEFGHIKLMNPQRSTVWY
#=GRX seq1 XX xxxxxxxxxxxxxxxxxxxx
seq2          ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 49", format="stockholm", abc=:amino, line=3, message="#=GR line missing annotation", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 XX \x20
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 50", format="stockholm", abc=:amino, line=7, message="unexpected #=GR <seqname> SS", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 SS xxxxxxxxxxxxxxxxxxxx

seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 SS xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 51", format="stockholm", abc=:amino, line=7, message="unexpected #=GR <seqname> SA", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 SA xxxxxxxxxxxxxxxxxxxx

seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 SA xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 52", format="stockholm", abc=:amino, line=7, message="unexpected #=GR <seqname> PP", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 PP xxxxxxxxxxxxxxxxxxxx

seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 PP xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 53", format="stockholm", abc=:amino, line=7, message="unexpected #=GR line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxxxx

seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 54", format="stockholm", abc=:amino, line=7, message="unexpected seqname seq2; expected seq1 from prev blocks", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 XX xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY

seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 55", format="stockholm", abc=:amino, line=4, message="more than one #=GR seq1 SS line in block", text="""
# STOCKHOLM 1.0
#=GR seq1 SS xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 SS xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 56", format="stockholm", abc=:amino, line=4, message="more than one #=GR seq1 PP line in block", text="""
# STOCKHOLM 1.0
#=GR seq1 PP xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 PP xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 57", format="stockholm", abc=:amino, line=4, message="more than one #=GR seq1 SA line in block", text="""
# STOCKHOLM 1.0
#=GR seq1 SA xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 SA xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 58", format="stockholm", abc=:amino, line=4, message="more than one #=GR seq1 XX line in block", text="""
# STOCKHOLM 1.0
#=GR seq1 XX xxxxxxxxxxxxxxxxxxxx
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq1 XX xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 59", format="stockholm", abc=:amino, line=4, message="unexpected # of aligned annotation in #=GR seq2 XX line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 60", format="stockholm", abc=:amino, line=3, message="sequence line with no sequence", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2\x20
//
"""),
(name="stockholm bad 61", format="stockholm", abc=:amino, line=7, message="more lines than expected; earlier blocks had fewer", text="""
# STOCKHOLM 1.0
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 62", format="stockholm", abc=:amino, line=7, message="unexpected seq line; earlier block(s) in different order", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxxxx
seq2         ACDEFGHIKLMNPQRSTVWY

seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
#=GR seq2 XX xxxxxxxxxxxxxxxxxxxx
//
"""),
(name="stockholm bad 63", format="stockholm", abc=:amino, line=7, message="unexpected seq name seq3; expected seq2 from prev block order", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
seq3         ACDEFGHIKLMNPQRSTVWY

seq1         ACDEFGHIKLMNPQRSTVWY
seq3         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 64", format="stockholm", abc=:amino, line=2, message="invalid sequence character(s) on line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKL^NPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm bad 65", format="stockholm", abc=:amino, line=3, message="unexpected number of aligned residues parsed on line", text="""
# STOCKHOLM 1.0
seq1         ACDEFGHIKLMNPQRSTVWY
seq2         ACDEFGHIKLMNPQRSTVWYZ
//
"""),
(name="phylip bad 1", format="phylip", abc=:dna, line=3, message="alignment length disagrees", text="""
  2    20
Turkey    xAAGCTNGGGC ATTTCAGGGT
Salmo gairxAAGCCTTGGC AGTGCAGGGT
"""),
(name="phylip bad 2", format="phylip", abc=:dna, line=1, message="first field isn't an integer", text="""
  x  2    20
Turkey    AAGCTNGGGC ATTTCAGGGT
Salmo gairAAGCCTTGGC AGTGCAGGGT
"""),
(name="phylip bad 3", format="phylip", abc=:dna, line=1, message="second field isn't an integer", text="""
  2    x
Turkey    AAGCTNGGGC ATTTCAGGGT
Salmo gairAAGCCTTGGC AGTGCAGGGT
"""),
(name="phylip bad 4", format="phylip", abc=:dna, line=1, message="only one field found", text="""
  2
Turkey    AAGCTNGGGC ATTTCAGGGT
Salmo gairAAGCCTTGGC AGTGCAGGGT
"""),
(name="phylip bad 5", format="phylip", abc=:dna, line=2, message="no alignment data", text="""
  2  20

"""),
(name="phylip bad 6", format="phylip", abc=:amino, line=2, message="line too short", text="""
 2 20
seq1\x20
seq2  ACDEFGHIKLMNPQRSTVWY
"""),
(name="phylip bad 7", format="phylip", abc=:amino, line=2, message="invalid character(s) in sequence name", text="""
  2 20
\tseq1_name   ACDEFGHIKLMNPQRSTVWY
seq2_name   ACDEFGHIKLMNPQRSTVWY
"""),
(name="phylip bad 8", format="phylip", abc=:amino, line=3, message="one or more invalid sequence characters", text="""
  2 20
seq1_name   ACDEFGHIKLMNPQRSTVWY
seq2_name   ACDEFGHI~LMNPQRSTVWY
"""),
(name="phylip bad 9", format="phylip", abc=:amino, line=3, message="number of residues on line differs from previous seqs", text="""
  2 20
seq1_name   ACDEFGHIKLMNPQRSTVWY
seq2_name   ACDEFGHIKLMNPQRSTVW
"""),
(name="phylip bad 10", format="phylip", abc=:amino, line=4, message="unexpected number of sequences in block", text="""
  3 40
seq1_name   ACDEFGHIKLMNPQRSTVWY
seq2_name   ACDEFGHIKLMNPQRSTVWY

ACDEFGHIKLMNPQRSTVWY
ACDEFGHIKLMNPQRSTVWY
"""),
(name="phylip bad 11", format="phylip", abc=:amino, line=7, message="alignment length disagrees with header", text="""
  2 30
seq1_name   ACDEFGHIKLMNPQRSTVWY
seq2_name   ACDEFGHIKLMNPQRSTVWY

            ACDEFGHIKLMNPQRSTVWY
            ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.1", format="selex", abc=:amino, line=nothing, message="Alignment input appears empty?", text="""

# No alignment data.
# Should return EOF.

"""),
(name="selex.bad.2", format="selex", abc=:amino, line=10, message="expected 4 lines in block, saw 3", text="""
# Number of lines in each block must be the same.

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
"""),
(name="selex.bad.3", format="selex", abc=:amino, line=1, message="#=SS must follow a sequence", text="""
#=SS  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.4", format="selex", abc=:amino, line=4, message="#=SA must follow a sequence", text="""
#\x20
#

#=SA  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.5", format="selex", abc=:amino, line=7, message="Too many #=RF lines for block", text="""
#\x20
#

#=RF  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
#=RF  xxxxxxxxxxxxxxxxxxxx
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.6", format="selex", abc=:amino, line=7, message="Too many #=CS lines for block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY
#=CS  xxxxxxxxxxxxxxxxxxxx
#=CS  xxxxxxxxxxxxxxxxxxxx

"""),
(name="selex.bad.7", format="selex", abc=:amino, line=7, message="Too many #=SS lines for seq", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq2  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq3  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
#=SS  xxxxxxxxxxxxxxxxxxxx
seq4  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq5  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx

"""),
(name="selex.bad.8", format="selex", abc=:amino, line=5, message="Too many #=SA lines for seq", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
#=SA  xxxxxxxxxxxxxxxxxxxx
#=SA  xxxxxxxxxxxxxxxxxxxx
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.9", format="selex", abc=:amino, line=8, message="#=RF line isn't in expected order in block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
#=RF  xxxxxxxxxxxxxxxxxxxx
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

#=RF  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

"""),
(name="selex.bad.10", format="selex", abc=:amino, line=9, message="#=CS line isn't in expected order in block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY
#=CS  xxxxxxxxxxxxxxxxxxxx


#=CS  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY


"""),
(name="selex.bad.11", format="selex", abc=:amino, line=9, message="#=SS line isn't in expected order in block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx

seq1  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY


"""),
(name="selex.bad.12", format="selex", abc=:amino, line=8, message="#=SA line isn't in expected order in block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY
#=SA  xxxxxxxxxxxxxxxxxxxx

#=SA  xxxxxxxxxxxxxxxxxxxx
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY


"""),
(name="selex.bad.13", format="selex", abc=:amino, line=11, message="sequence line isn't in expected order in block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
#=SS  xxxxxxxxxxxxxxxxxxxx
seq5  ACDEFGHIKLMNPQRSTVWY


"""),
(name="selex.bad.14", format="selex", abc=:amino, line=10, message="expected sequence seq4 at this line of block", text="""
seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seq4  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
seq3  ACDEFGHIKLMNPQRSTVWY
seqX  ACDEFGHIKLMNPQRSTVWY
seq5  ACDEFGHIKLMNPQRSTVWY



"""),
(name="stockholm.bad.7", format="stockholm", abc=:amino, line=3, message="faux #=GF line?", text="""
# STOCKHOLM 1.0

#=GFX tag\x20

seq1  ACDEFGHIKLMNPQRSTVWY
seq2  ACDEFGHIKLMNPQRSTVWY
//
"""),
(name="stockholm.bad.8", format="stockholm", abc=:amino, line=2, message="No name found on #=GF ID line", text="""
# STOCKHOLM 1.0
#=GF ID

seq1  ACDEFGHIKLMNPQRSTVWY
//
"""),
]

# files that could be in more than one format
const AMBIGUOUS = [
(name="phylip ambig 1", text="""
 2 49
seq1      AAAAAAAAAA CCCCCCCCCC
YYYYYYYYY DDDDDDDDDD EEEEEEEEEE
YYYYYYYYY FFFFFFFFFF GGGGGGGGGG
HHHHHHHHH IIIIIIIIII KKKKKKKKKK
"""),
(name="phylip.ambig.1", text="""
 2 49
seq1      AAAAAAAAAA CCCCCCCCCC
YYYYYYYYY DDDDDDDDDD EEEEEEEEEE
YYYYYYYYY FFFFFFFFFF GGGGGGGGGG\x20
HHHHHHHHH IIIIIIIIII KKKKKKKKKK




"""),
]

# the same alignment in another format and in Stockholm format
const PAIRS = [
(format="a2m", text="""
>seq1 description line for seq1
ACDEFGHIKLMNPQRSTVWY
ACDEFGHIKLMNPQRSTVWY
>seq2 description line for seq2
ACDEFGHIKLMNPQRSTV--
ACDEFGHIKLMNPQRSTVWY
yy
>seq3
aaACDEFGHIKLMNPQRSTV
--ACDEFGHIKLMNPQRSTVWY
>seq4 \x20
ACDEFGHIKLMNPQR
STVWYACDEFGHIKL
MNPQRSTVWY
""", stockholm="""
# STOCKHOLM 1.0

#=GS seq1 DE description line for seq1
#=GS seq2 DE description line for seq2

#=GC RF ..xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx..
seq1    ..ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY..
seq2    ..ACDEFGHIKLMNPQRSTV--ACDEFGHIKLMNPQRSTVWYyy
seq3    aaACDEFGHIKLMNPQRSTV--ACDEFGHIKLMNPQRSTVWY..
seq4    ..ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY..
//
"""),
(format="afa", text="""

>seq1    description line for seq1
..acdefghiklmnpqrstvwy
ACDEFGHIKLMNPQRSTVWY..

>seq2 description line for seq2
..acdefghiklmnpqrstv--
ACDEFGHIKLMNPQRSTVWYyy
  >seq3
aaacdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWY..
>seq4
..acdefghiklm
npqrstvwyACDE
FGHIKLMNPQRSTVWY..
""", stockholm="""
# STOCKHOLM 1.0

#=GS seq1 DE description line for seq1
#=GS seq2 DE description line for seq2

seq1    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
seq2    ..acdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWYyy
seq3    aaacdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWY..
seq4    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
//
"""),
(format="clustallike", text="""
EASEL (X.x) multiple sequence alignment

seq1 ..acdefghiklmnpqrstvwy
seq2 ..acdefghiklmnpqrstv--
seq3 aaacdefghiklmnpqrstv--
seq4 ..acdefghiklmnpqrstvwy
       ****************** \x20

seq1 ACDEFGHIKLMNPQRSTVWY
seq2 ACDEFGHIKLMNPQRSTVWY
seq3 ACDEFGHIKLMNPQRSTVWY
seq4 ACDEFGHIKLMNPQRSTVWY
     ********************

seq1 ..
seq2 YY
seq3 ..
seq4 ..

""", stockholm="""
# STOCKHOLM 1.0

seq1    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
seq2    ..acdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWYYY
seq3    aaacdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWY..
seq4    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
//
"""),
(format="psiblast", text="""

seq1  --ACDEFGHIKLMNPQRSTVWY
seq2  --ACDEFGHIKLMNPQRSTV--\x20
seq3  aaACDEFGHIKLMNPQRSTV-- \x20
seq4  --ACDEFGHIKLMNPQRSTVWY \x20

seq1  ACDEFGHIKLMNPQRSTVWY--
seq2  ACDEFGHIKLMNPQRSTVWYyy
seq3  ACDEFGHIKLMNPQRSTVWY--
seq4  ACDEFGHIKLMNPQRSTVWY--

""", stockholm="""
# STOCKHOLM 1.0

#=GC RF ..xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx..
seq1    --ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY--
seq2    --ACDEFGHIKLMNPQRSTV--ACDEFGHIKLMNPQRSTVWYyy
seq3    aaACDEFGHIKLMNPQRSTV--ACDEFGHIKLMNPQRSTVWY--
seq4    --ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY--
//
"""),
(format="selex", text="""
# selex comments ignored\x20
#=RF ..xxxxxxxxxxxxxxxxxxxx
seq1 ..acdefghiklmnpqrstvwy
seq2 ..acdefghiklmnpqrstv--
seq3 aaacdefghiklmnpqrstv--
# selex comments ignored\x20
seq4 ..acdefghiklmnpqrstvwy

#=RF xxxxxxxxxxxxxxxxxxxx..
seq1 ACDEFGHIKLMNPQRSTVWY..
seq2 ACDEFGHIKLMNPQRSTVWYYY
seq3 ACDEFGHIKLMNPQRSTVWY..
seq4 ACDEFGHIKLMNPQRSTVWY..

""", stockholm="""
# STOCKHOLM 1.0

#=GC RF ..xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx..
seq1    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
seq2    ..acdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWYYY
seq3    aaacdefghiklmnpqrstv--ACDEFGHIKLMNPQRSTVWY..
seq4    ..acdefghiklmnpqrstvwyACDEFGHIKLMNPQRSTVWY..
//
"""),
]
