# Exploratory Kalgutkar/Soglia-derived alerts, not a toxicity prediction.
# See README.md for provenance, corrections and known definition problems.
# Requires tsubstructure -M imp2exp (explicit hydrogen atoms).
c1ccccc1[NX3]([#1,CX4!R,$(c1ccccc1),$([CX3](=[OX1])[#6]),$([CX3](=[OX1])[OX2][#6]),$([SX4](=[OX1])(=[OX1])[#1,#6])])[#1,CX4!R,$(c1ccccc1),$([CX3](=[OX1])[#6]),$([CX3](=[OX1])[OX2][#6]),$([SX4](=[OX1])(=[OX1])[#1,#6])] KR01_anilines_anilides
[#6,#1][NX3H1][NX3H1][#6,#1] KR02_hydrazine_hydrazides
a[$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[O-])] KR03_nitrobenzenes
N([CX4])([CX4])C1=Nc2ccccc2[NX3H1]c3c1cccc3 KR04_dibenzazepines
[#1,CX4!R][NX3]([#1,CX4!R])[CH2]c1ccccc1 KR05_benzylamines
[#1,CX4,$(c1ccccc1)][CX2]#[CX2][NX3]([#1,CX4,$(c1ccccc1)])[#1,CX4,$(c1ccccc1)] KR06_propargyl_amines
[CX4]1[CX4][CX4]1[NX3]([#1,CX4,$(c1ccccc1)])[#1,CX4,$(c1ccccc1)] KR07_cyclopropyl_amines
[NX3]1([CX4!R])[CX4][CX3]=[CX3](c2c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c2([#1,#6,F,Cl,Br,I]))[CX4][CX4]1 KR08_n_substituted_4_aryl_1_2_3_6_tetrahydropyridines
[NX3]1([CX4!R])[CX4][CX4][CX4]([OH1])(c2c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c([#1,#6,F,Cl,Br,I])c2([#1,#6,F,Cl,Br,I]))[CX4][CX4]1 KR09_n_substituted_4_arylpiperidin_4_ol
[CX3H1](=[OX1])[NX3H1][#6] KR10_formamides
[NX3H1]1[CX3](=[OX1])[CX4]([#1,#6])([#1,#6])[NX3H1][CX3]1(=[OX1]) KR11_hydantoins_glycolylurea
[#1,#6][CX3](=[SX1])[NX3]([#1,#6])[#1,#6] KR12_thioamides
[#1,#6][NX3]([#1,#6])[CX3](=[SX1])[#7] KR13_thioureas
[#6][Sv6X4](=[OX1])(=[OX1])[NX3H1][CX3](=[OX1])[NX3H1][#6] KR14_sylfonylureas
[SX2!H0][#1,#6&!$([CX3]([SH1])=[OX1,SX1,NX2])] KR15_thiols
[#6,#1][SX2][SX2][#6,#1] KR16_disulfides
[$(c1([OH1])c([OH1])cccc1),$(c1([OH1])ccc([OH1])cc1)] KR17_ortho_or_parahydroquinones
[$([#6]1(=[OX1])-,:[#6]=,:[#6]-,:[#6](=[OX1])-,:[#6]=,:[#6]1),$([#6]1(=[OX1])-,:[#6](=[OX1])-,:[#6]=,:[#6]-,:[#6]=,:[#6]1)] KR18_ortho_or_paraquinones
[$(c1([OH1])c([CX4]([#1,#6])[#1,#6])cccc1),$(c1([OH1])ccc([CX4]([#1,#6])[#1,#6])cc1)] KR19_ortho_or_paraalkylphenols
[$([OX1]=[#6X3]1-,:[#6X3]=,:[#6X3]-,:[#6X3]=,:[#6X3]-,:[#6X3]1=[CX3]([#1,#6])[#1,#6]),$([OX1]=[#6]1-,:[#6]=,:[#6]-,:[#6](=[CX3]([#1,#6])[#1,#6])-,:[#6]=,:[#6]1)] KR20_quinone_methide
c1ccc([OX2]2)c([OX2][CX4H1]2[OH1])c1 KR21_benzo_dioxolanes
c1ccc([nX3]2([#1,#6]))c(c([CH2][#1,#6])c2)c1 KR22_3_methylene_indoles
c1ccc[oX2]1 KR23_furans
c1ccc[sX2]1 KR24_thiophenes
[$(c1([#1,CX4!R])c([#1,CX4!R])[nX2]c([#1,CX4!R])[sX2]1),$(c1([#1,CX4!R])c([#1,CX4!R])[nX2]c([NX3]([#1,CX4!R])[#1,CX4!R])[sX2]1)] KR25_thiazoles_and_2_amino_derivatives
[SX2]1[CX3](=[OX1])[NX3H1][CX3](=[OX1])[CX4]1[#6] KR26_thiazolidinediones
0[!#6!#1]&&>0c1ccccc1 KR27_arenes
0[!#6!#1!Br]&&>0c1ccccc1Br KR28_bromoarenes
[$(n1c([Cl,Br,I,F])cccc1),$(n1ccc([Cl,Br,I,F])cc1)] KR29_2_or_4_halopyridines
nc[$([OX2][Sv6X4](=[OX1])(=[OX1])[OH]),$([OX2][Sv6X4](=[OX1])(=[OX1])[OX2][CH3]),$([OX2][Sv6X4](=[OX1])(=[OX1])[CH3]),$([OX2][Sv6X4](=[OX1])(=[OX1])[CF3]),$([OX2][Sv6X4](=[OX1])(=[OX1])c1ccc([CH3])cc1),$([I,Br,Cl])] KR30_heterocycles_with_c_2_lg
[#6][CX2]#[CX2][#1,#6] KR31_alkynes
[$([CX3]=[CX3][$([$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[O-])]),$([CX3](=[OX1])[OX2][#1,#6]),$([Sv6X4](=[OX1])(=[OX1])[OH]),$([CX3](=[OX1])[#1,F,Cl,Br,I]),$([CX2]#[NX1]),$([CX4]([F,Cl])([F,Cl])[F,Cl]),$([CH2][OH]),$([CH2][$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[O-])]),$([CH2][F,Cl])]),$([CX3]=[CX3][CX3](=[OX1])[#1,#6])] KR32_michael_acceptors
[$([CX4]([F,Cl,Br,I])([H,!F!Cl!Br!I])([H,!F!Cl!Br!I])[H,!F!Cl!Br!I]),$([CX4]([#6])([F,Cl,Br,I])([F,Cl,Br,I])[H,!F!Cl!Br!I])] KR33_alkylhalides
[#6][CX3](=[OX1])[OH1] KR34_carboxylic_acids
[$([F][CX4][$([CH2]),$([CH]),$(C[OH1])][OX2][#1,#6]),$([F][CX4][$([CH2]),$([CH]),$(C[OH1])][NX3][#6])] KR35_fluoroethyl_ethers_and_amines
