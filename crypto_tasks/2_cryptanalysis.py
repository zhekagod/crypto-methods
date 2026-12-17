"""Задание 2. Криптоанализ шифра простой подстановки и шифра Виженера.

Все функции сначала нормализуют текст: остаются только строчные латинские
буквы a-z, остальное отбрасывается (normalize_text).

Шифр простой подстановки
------------------------
Ключ подстановки — строка из 26 различных латинских букв: key[i] — буква
шифротекста, в которую переходит i-я буква алфавита a..z.
Криптоанализ (frequency_analysis_attack):
1. Частотный анализ: буквы шифротекста упорядочиваются по убыванию частоты
   и ставятся в соответствие буквам английского алфавита в порядке убывания
   частот (e, t, a, o, i, n, ...). Получается начальная таблица расшифрования.
2. Уточнение: локальный поиск по перестановкам (обменам) букв, максимизирующий
   сумму логарифмических вероятностей тетраграмм (4-буквенных сочетаний)
   расшифрованного текста. Используются несколько детерминированных
   рестартов из частотного приближения.

Шифр Виженера
-------------
Ключ — непустая строка латинских букв; шифрование:
    C_i = (P_i + K_{i mod m}) mod 26,  m = len(K).
Криптоанализ (vigenere_crack):
1. Длина ключа оценивается по индексу совпадений (IC): для каждого m
   считаем средний IC столбцов letters[i::m] и выбираем наименьшее m,
   близкое к лучшему значению и к IC английского языка (~0.0667).
2. Относительные сдвиги delta_j = (K_j - K_0) mod 26 находятся по взаимному
   индексу совпадений (MIC): столбец j сдвигается на s букв влево и
   сравнивается со столбцом 0; максимум MIC достигается при s = delta_j.
3. После фиксации относительных сдвигов остаётся 26 возможных ключей,
   отличающихся общим сдвигом base = K_0. Перебираются все 26 ключей
   (bruteforce_base_keys), для каждого расшифровывается текст и оценивается
   по тетраграммам; выбирается лучший.

Тетраграммная таблица (топ-2000 тетраграмм английского языка) получена из
пяти общедоступных текстов Project Gutenberg (Pride and Prejudice, Moby Dick,
Alice in Wonderland, The Adventures of Sherlock Holmes, Frankenstein),
сжата zlib и упакована в base85, чтобы файл оставался автономным.
"""

from __future__ import annotations

import base64
import collections
import random
import zlib
from typing import Optional

ALPHABET = "abcdefghijklmnopqrstuvwxyz"

# Английский алфавит в порядке убывания частот (частотный анализ).
ENGLISH_ORDER = "etaoinshrdlcumwfgypbvkjxqz"

# Оценка IC для равномерного случайного текста: 1/26 ~ 0.0385.
# Для осмысленного английского текста IC ~ 0.0667.
ENGLISH_IC = 0.0667
RANDOM_IC = 1.0 / 26.0

# Топ-2000 тетраграмм: строки "грамма log10(частота)" в base85(zlib).
_QUADGRAMS_B85 = (
    "c-l>zS(fTBldazwMNQz=qA_lUBe1}(V_W>TNs1c%-4U@vBA@bGYOE#{jT-hL?Em%u&i`Gtr~0rDaaHK9-C+R<T)U"
    "<{e8zncsIP5xNDo5OR8nR$XzN4IGR+aSJseKe`GA@Y&gbrsJmuV+57D7IqXlDH6s}cw*gZu*`ks1)uD!}fXMy&Fl"
    "yR}<w3j2w45K!utpFP<Xe)d){#obR>-BgTpM!S0ZJOo~!=hEUZPgrx@MmSZV~whxmaV%S56DHRs>8-I-SKojAYm|"
    "QkJ19|LU%s5hdnW+!bev&r>l?0!!X`0rM{dF9}uBEM6V44Cq4ZTt{8(SQ>x41v8LIeZX}yk&|azo8g1FSu0EjG-~"
    "al5m;XK<PbXwcZvz=o9XG%klZEbV2930Bc@kQwdNk-R(zZnC4q;~nm*e&D(FqplWESG0P(ecCBdrQobbHrv6Sy{q"
    "EzMS@#!%s#!9d0uf}qe`w6>SQRfacy38;Ey3z{pspu-Djy9OgFat)A~>;0n`MX6vCI2~*Blx0rG4n1YJPp9(<a<G"
    "pEIzM3|Tx6)20&zi+&ER@Iyj7|IX9(YiV{kfO>O=el%XY?qpaSjbNd$I|i<P-xezq|7gv;TZ-YcO+b0%wOb=EPs8"
    "C*{g3hUgdveo!dxL&S@aATSJtP*0`>gsxUdbewg8y287r>-H_ae5FMH1y7F?d7oe=+uy^TV&_3Y7bwpt*K;b2Bx4"
    "k%=}KM4@nmwpsnh|>b12Z2RqBOkev@!x<Yq6A9f$N4ib_$+o!I%KqF1e)?xw1joC~&Fk9P53#@IOiKRB@e8lihY{"
    "3~4dkC9VeLkY0C?5>ED`3=CpHIh=sG4MOJ|9*})%k=8hPYVOCrDN7$A!=x))<)5To3({2(8M&$DmVHqf&J~BO8{f"
    "we4~e)wx9jNa8<l^`(Lw>^7p1FpPmWr^3`n=xBn-wJo!Ag`pZe+w};kf?OKlJCU;uKm}`LHV9wuAH71mK+~ijST_"
    "Sm;+->hzSb(EtQtBI<yi(xb5A$>P7S>ise}~P=zz}k6w7ms*?zy0jcDB+4>RW!s!A82m1$1L!!)si2Hl><e=);M8"
    "9g@`>&>ecZHe))GHoTwffcln_^%HYG(HA|b1K>eeY1h@V6%D{M+3AveoezFjQ*Vtqw{Y`AA+t^8<4KXSP!8mbO#t"
    "f8_}*6L9&GbZQH`i*lb^pX!SPs+8+qW1$xwG8(IV1PBvMWldQ&It-h#OE~e6;Phe?xQx2CilsBYzFgUA%v<l7;7l"
    "36GUA0i&F8GtRz?7?4Kz`@a)Q30i!sUW41k4Gc6{*@Xz)U5B4izLX(}~2-I&PQhB$LIDisqZsX0=sVb7^Los)qU4"
    "KP)5TwwmyvX~)CU$KZ+y#?18wFl`fs;&Ro6v2TQ0TCG;*Qe!P(8utuwwJEvOm-Atwgj^c2=<#FCX-*A%q`}6z!H7"
    ";&PnQNW2N`DyCTpWXzKBJKuCrD*5SQ(JXKkXQ|4iK~K;kC@bQ?~9wXK1!f(o&0?eTKh-?mB=Zd_Rxar0nx_Y7#Xe"
    "YBNTlCz1K+Bv~(2P?C1Kst!a%crrsh$(oa4A50p8yp^t+sJG+#3j8Qpvm7W0q)ll|Li**20l^|!;66IVCn=a(bxA"
    "hzYJi_rqR@Gb;Nh3l>Ql9uUHr+{(w%@Q^@cNE6czxY#)=V>U5Hsn-c*O+~2+iXH3>;*10-ieg^6{NM&=leXXI@sl"
    "{aN{EjRpG|jTXWS~Fkkzu3uufz%7sX8mDa(GYEl;O|202O=a2R8I9t7I5iMwO7Qg-Se!`JDltw`aSEdP<)q!%mG<"
    "VQFDb*|tk9Qsor@;_Xd<!}JMjPpCyk_YBBI5QRd`rx2kO4In!^O?8ENgoxSt0o0=GY~XdFkBKQ*GFVu%!A0x>KZ<"
    "+^D>xt(+P1~WY-mpO2^I(slisRQlVb`J{t~8s7)_9_5c0&;2<XJlF<UF%6Z<1@r>9z7vCOctmJDz(tOerKkDDnJf"
    "UGRD3ssHz3A@=-g&}RscG5u{GhpJj3~O|N#NTNbs=8`r+-w?aNXX)ID*hWp=R**EO?j)O3v{U~F`+$u@~SzC@Bg&"
    "sh~mP)6X4>Y0V6@2g_Qv9k9EFecv9U~4Hn?Iao`&<Ih*NtgqKj>RA~yUx4Ole+jdi2a8OP%jgcUN#Q9P1g&_cs*r"
    "ck3B8C%eJ#Ar6KfYvI#4>Rj|1Sfkl-U~5Rd==k+JEx_X*=;8{?AgnV<la%7IY`^23PA(hn`N+oKppu9A>Le;`7;T"
    "OYFRku|T+)?yV51K@vTsMSMydtN>&5$pFo%1A_PoqjR@aay>#l!7?R62j|BejO+2D4c!eYX^vNbhy`&pD}d}k`;Q"
    "rJabyYv>HorwWiV72kDGxQ%J|_&VZ;$C{>$*D>|Bp<w#UUfcRfKTMmo;dldOg92d0T1J)xm9?I}Fa%V8ePv%4ZnI"
    "gE(Q4KR%pl@NSW5lb64n0k1fv9}aB<%c+%)x4h1R~c&?9r)C+ns26D5dP1B03E;4YATE?zjLlSk;Ir`_u&;tbeyk"
    "nVh`KKZVRB>TLvhHK!DME`bPoCHW|Rx4ZDSXS9pM8&GrlsF@p=la^aG>Uc|64h*St(<|0DjgD8OY7c#`V$u->gMs"
    "^AI3@|J#15dT5ExBGKTpm3|Hg499wL!-}={N(>pOxQ%c|Po1Sq9#=O3ZHPZyB&MhYS#dJ3+T59tLoA$IY{$3rJxF"
    "XehdE4XtX`mi&%vK&%vhft8`v6{<q48OwB9o6W*il=t1VzX8?yRl}r}f^<D~m>){W^(@Zz#0n(nN?ciJoJ?@Y(0{"
    "#ZanN(s@cA&j*6k}6;4>u?q$})Pc)gfS_N#oE31FF77p|Rdn>a`|N=PkQY~@<0B~0qg>?$Bw-80;yxdZ@MO_wTxu"
    ";nt4-rihYgC~0`0A*=oP-C*z+yX%K#Z+U>t=wHfN0IWMxAmvKLX_!x0Fcd>vjE(XEyEBe8_^oR<<7mQYu%{HSu;S"
    "wep5CF*$-J$hU6=&Mp*tBSAIu4hwv|Eh&^?0t?t)iU1(%@ed;9&Mb(j@_SC-9K<{9c5unn-#F=ZbnC{#*0d%q&nb"
    "L}xdhk1N05@(#DU1wX0NvqB+o-Vms&91@lk+36xx#M|8Nt$S8J@0t1z;p@1noj!fbQ2-!exAu+2E95$;=rR*OqN9"
    "o;R1708E?BTnmBS2CuEtP~Ix&U>D*(I<&HWVg{^c8-wnw;TS<eQf_!DOcNEcMB>4<We5F+RbK!fePkFIq+BIN?|o"
    "^CMaR-)HiR!P*DeB(H|tN=Tt&nPt=J!GK8a=SVU8IP2e1O^_C5?51}YSIlNDgz44`))VUeKrCuF$Onpq0H&iW|sK"
    "3%q2ynx8D2DGxd_{p#hk>62AW=jTQX}NwBpvXgpl`(pKgm1aM;@v=k6uP<!aDJ?9C(+j{n{&Eow+l=(;tB)xj%DK"
    "xpaT3D)>c)AH`TfVJSl>NeRT6`3Doxd9ccfhXXga&T(p*wvxzsjuQ9{Uh#w$F3f|CGEyl~BldvKV88B>C!5Pzt(O"
    "EOhl-~M$QvW(-SbTm20)-C%Kb{st0Yhz_J7YCQ#^_M668?Jy02HzLIajEf`al69W>bHLx<w$d5L$6tw+zVk$}m#m"
    ">oXJ=bQMz?*#_dk3qW>k5YG}6Gp;wtT>u1b<kqsi2?6N|a7v=B5&}PZK~G=QiS<RcH)o2NKw4}st-ip7KKwfZJ)D"
    "06{L$^6GAwjT6wvJ{0|FbCK^zRf>|3Dsk4l8RnxRzq9|qs`MRq6So-#ls&KX7?8~|Dg9+nJH%2S3&@3xi*87lrS!"
    "`O4&Dm@uWHXyRa`{zR?5V`fLkj9@Btcz5#aW|r_sv6Gr#@fV{`m^%|h2$eDu;r?u0+uH=QiZ@~OJ*Bk!)0I0JmUI"
    "#(j%XHh8L0uGS;t{VTiMh4!mG#=$_&0OH%;8Sb@6_q8xYpxemE%{PSEh#BgVdcpI;<7Wh~IrLg&$6IkeaDC`XXYw"
    "^++`bY{`v!9Z3rzDy)H<dDB^U(q9kXS;8kf$#YU2R--^XkQh!pgwN6j+m4S_MQ_Y>w=D?9~1O)9AARSe~8@F3xl0"
    "(uAdiL4MhChW!wCf6f4<I%a_H5;82@m<B)%PW-4ifa9I>Bk*v`RLjQamsUm~j2vD8_{!EC@dm?Sv8KW;1!j}w{4k"
    "ddAmQbcWiSSTn+XP=@XY|-{md}L8!KqU6Y^H;Ucmau5E+uzvTc$WMAqWjLG!JIPC}lT0V}4!Os7%dL&r?v>jTn=^"
    "bY(^bJ3ljIRnI!6~MH?N~HpumqCOacu1qL#nm)LQ=g@6DZ|L~1%=I5NrM%f9`iRtSiI^+8@gw>yG0jRU9Ahm5A|r"
    "%YS<Su><rlJ7UBOR(&)8NT;WY)B#;(bjP@e(HvK^QSZ!^kHwHomMDk-vVf0?NP{i+*D@$OFKPk6x|CeE*%T~8=*<"
    "MpD00)E6>Q224VvAK07(5uf_5yG^ZK%X;Mc{eQkRBY64paYtD`aq1;~Fx+mtzGI8FAZ00a~3YP|<gvIoWPn+;`Ev"
    "rzhPN0W9Y|!+r4DYH=sGTZR|?c!jw9WSbHvSdLj2Hy;96B}0alXNL-5*-HupUM)r=`&H><DGHe2WN^|LW5@utvu9"
    "Wsq%`W#?zR9G0yh^Gpl-JekoY~rgFaGo#PGt~7&DBsmyz2UVJX?Z6tU)rf&ZUe0S12DhLoXCOG%k>ZI!IxnHA_EO"
    ";|GQ+}&3|-1*LcF0c&zDoFCz0RHHUN9WB^u3d2J2s-GD5w&%yfC#|`L^sx!e$6mM&vurr{yt_{sQH@H1s*=nF%$-"
    "BF@rSC8SsBe*$`+E#IN%2Tr{|wGwk6f+au)fKy4%ktl*gnQeolAYIC~EO_;D}*ysf)gbbqN_fTNr4HbnjrR4`EW@"
    "{wI=tG8`dk)PBiVI#*$PiuL1YXI<x|73(zXIc(vn>F-9WrbT`<nAn4=DN!qc=wYCiGsiZRP+rXWen8@Cm?d_ZfB`"
    "gEz9h*;CyrtUmB^nuL(nnsbKvSmO{gyjQR7D)MFypu#_@8ilt{umA*h&k(pV-JI)-Y+8g2v45lj(R&Kz(9`)*h+!"
    "|V(veYs{h2fDbXS@)qUyx0<VFv~`fbQCeZ8T8KCJf)iJN2!k#0nD!TNc*yh$iB(REiyJP>OxXW8?%0~dwB(^v<q`"
    "XcAS<0EF+_OxbzdMeovZoe`>*YP{Dp^|J<$$(pK3J*qy3Xxu#0z|oF3;#F<7jsVM3~*FKhK<LP3jcY>n4!OY*&Nx"
    "w_Nf<0A8$dewGA1*+%{3@dFa&0*&)KLAw$m)uDKuvgz{%|WcS!rfB?ooUFt@T3qK5O6kx!{3|O;PK?P;^cvHj5*<"
    "sH;6a|d+J419$F0gs$1ki;c14PFZaRomF&S1<Cc!#NxlgQp>M~@{Ro+5#O+bq4HHB%o5%(tIxv46iZth`s#R5GI6"
    "C1~W3vv>6*5dOT?jkw{|Z*sE-A{H{dUa>%QV^oRwzo<3@R>m?4@SAOZB!o-c^-#c2r40K(-764w3#}U28cz?3vcT"
    ">d);7(}sc)`laX~pc0{?k?8NmFdLJ=6&SYY*~dDW{Y7O*Q|X~qnJw{#i}?x1`#tULx+*cjX?z$Jf{GCX~;GI8Ta<"
    "(TzJ)hPfI+?SNzy8!PA=Hr&(&SMpW<W<Wt1VbwYSf-ExLY@l5?<WJ)C|dyMba53e5OyDsRu4i-Hh5eGo;=G@*clZ"
    "l%ycIkInw^n!&gYIcLeS{=xu5^^>;d&3TtH5c8X24E-<<BuH^*xVYlfTIRv=#%&4iW<}gikJp{I3`ymQ(<}yR*dY"
    "If|2w+P044bbxIr)BY1EQ%VV##FySTc_cSPM4RdL};hONQ9fZVO=5+jkmuXl+MEVQ>i%Sa^+5;o&3N$Y%D3KA*tX"
    ")kdTD0%*VldWL-ph^%aW<RJd-wozdB`H{2t58Sj2PZtV-?QL;=BR6GNUyY3!@i9a18dlCER(Bc&;=<J^u<#0n0%q"
    "i2hCiOZDC~(=Mj`j7(YxVe1{8T@SVkWM^|-j|HHeJsk|DYDHgZ?j4VXaUH3fws{$zV`1H5TvpJMr@41@dr0wV)Lg"
    "_Rp#mcp}Lh0V349Ff51n=;%P+*t~53^WqPF5ECyfFN!e;=*+*u)A+5@LoMz1#KC;wo3FUr(PiNG^uGN{C9a1fbYT"
    "-3HuUNfI^^<3*2}EqLI)Swsp_&N|Xalxer4I#28FzYf*MvhHbDz088m96apj98ymS?5#2v%ZLhPWKq~(-yeF=b4g"
    ")`NFF@hp^47_zl}oR{#w(TzAD)gWtlU>_x{KV_qTeepyC(1CPQA;h0494V(A(CyLKyp!vOL)ZIWyXLJEM_%oiF!l"
    "^pfXFAr}~V9HlVjE&yP}$5O^UE&;fcDZ|cfN2|^Cf!wA`4?1QFAMa@+CwCNoftbs*h>RA_k6e<Dyd==dgMo$Kx&m"
    "V20)cC;J&F^|AW~sSuULQqM=O_BVX4;)P@Q9jw9fGdB3n@D5&f6}f%G>+{~1cQ_wL^TpaDyUdobs;J?gQs37<mGq"
    "a_6h)m)&TzZq`-V{+Xd^)|N!HVQXRu)^@0GV+Rx!jq1SLYQWzwDK^)7Olb(_IHMzt~<eGR3YUl0X(QW6%cf-rA!_"
    "jz{V?8tsKb>j6xN{{hl)Hi;s@DhP>fr+5UV=Iz1h;GABKwG{vQW@vxyf$-NC8ZYiwZQvnF#qhy<=Ed#8_n&CscZ5"
    "52BmD|&~k@pKB!}R4?3(UOitMKJ1Pb+&4X=WD$pnCTV16D?cefJ7v+y1qO49Q35gqRj%@XoNfTnk`8rUIc41tJ%Q"
    "yaa%v_{*^HZl1yBqXU?u=>vr+`sgTZdxkKlCBuvRA(rCPC_5PNmA4FI?*k$?1{lIAjJwZiCl1r6WJ72+WSBz#Efw"
    "@W22y6TcP#DsB!P`-7X|phAp=~?DMMVif(3ROz4m;*NOZVoz~F=o$){0HJU_k`&UzTM7FZZSDMY#v3KK25LgH?ol"
    "}VpcW{KWv_@j%<fdcJ<0%FLLE$Q1a!t~`VoUd|T&$S@1aVtz=**>wrPPsle8tr~E;G<K9ZSx8MqYKg*PW|foO<-r"
    "hp@2maN;clzSNO+UAnjTAxF`n#I~}w3a+Ez)4wb+So=k?_#quI<QScPGZL-?7y~0Y5OCit`Qh<7TW%$wpDvUH>tv"
    "o+KceV_OxnhREXAbS9x}t4UfjDqL1bQC>fxu0r_HxyCMj=CVQPz~lgS9os!<&~<+Kb%vSZO2#zVwybi(Ja*4OWGf"
    "XQ2uRY)Z;VKe4Sah<!A>tq^(HN&y;e%K)J$Fwn(m<()*BxM&5SmDdb6H?H=a;-}2=GzZYi@M1w*VMO1%rvUD}m8>"
    "u_<Wbldq$up^St_`_y>l{i|NDwRWo`wQo+2hE(h!h6L)?4}t}1+chSBwoKu@nmA;!Iwnc~hex@5*%hPw-e0CWQf9"
    "&6#{Hdx@{CP!fS1sJfQq=dgQ!^ji0R_>s$;l5``+`Li<E4`XZua!MYN?MmOLkwKOa*m!{Tm%*dcM5U&&E|_%V0Cj"
    "SurW3>;9h`3$u{#{n^isfM<pcPe&FjWS^(1W$$<E&&#<Psl-UMvj_K<$10oSZg*E4cC@}MGgu<Tay9mIz7Kke~#Z"
    "@*WT_Xw1u8{=Bzp+5%K83=2{YgpxybDr+`#YL4zf2L!_RKWWjS%QJJEB(@+~nwH&&q{y)yvEGA;Zp-NQDRE5``!C"
    "xD=Lt3qQaykW=}c=Vl6#w~j2uE6_9k^uA>n+{w~oeK)&W!9tHqA^lVUT~}ZmsnP@jBRz!=Z>U%W?#I`sN)7>12CU"
    "#E1Lo(G;lt?A%Is;#5N6vTQh=t}OUgp0L>^6i5*-Wytj0aV9_=-erEvdE0RwW+5O}1Z03BaygARKCR6UoE-rZ`-E"
    "5?65jRIJIV+J&>q(mMDDfGMstN<VBR<gNNSp~Gg0xM%$%f_qFZ7qj1JRDZIxrhmj?r{lBZkYs@C)KTHV|=QxuRj$"
    "al;L;k=I}TA1OrxIOagJIS5r$|;%Y-+8f`C4p^t0H2Gu)eNZja97=pb}W=g+hczR%?DUZF>7MAT(s{Xj_NXq(?4J"
    "&Ie6}(qMCvm;YC}7Q90K7-9pcCOsKV{tg5*T?6SRu`0sjZJc-wC|U(8|-+$AdnF0Gx$A!@|Q8h38;9&I;R1*HGRa"
    "!dtm#h%XAc!0fBO(FdPws6J2hITcu4tv4F5+r?_j#`8vnjaxcxqc?xKwgn>3%@k&COe-M%=`#d(BeV=}CMc|ZD6s"
    "H?mcr&rRRBQ&yIr3TFZW>uU|04G2ua@=7QTR0fO=y?<rawh*8*@8_YBb2Ylifo?rm&e>{+t$zNNy%y95evkHobC-"
    "#-xOQz}(Yu5JbPMC~E~i^CLoGvr=?!1#}9P~bVmZ-$9Cq7(+6z9>8bmzhA~MR8{H36}4CKjot<pNF*au(Wr96+n1"
    "8W>|f)^f4-r<l0u=2ykOfVc`L}!h7jUw#fVO3jO%7RgWO!5bxogVfxbF5x`J|3>c6CPo85a%zPuQ@a1)g7M`Y@mQ"
    "NX0*L(tRKJ2k<9-9fwX<afv58r-ZT{A3v6WO+MT9LeJ@l;oDwRpF@eP%E&rOZ12q|EUL?!2<2u<)eID%ht|^~#I8"
    "Etb8wU!M&BeEUqGf76u`_>0~Gz%5S+;JyB&ygc5P{oc58VJLjOp@1pbH7tekZtrQ^?kG?5XtxERM#lnA?rjL9WLN"
    "7H)<`!`Aog@u6ao!@calfET#W*QdyoRXyB-2F4+X7^Z!>gf-5^RCU~*!H_`ml8gGV0%JCEoUFeT$pZM0be>lh1!j"
    "lq!YE6*OV3v4{jRT$zjWJn9W!R{)14pdwMy>D6=c;~M20D=lqQ{0*f{7<0X(O*g#z3N5}$nP1V@B9d?kxsC{km%J"
    "2Y<$$x%FFJaHwqQLw;xCzunWLf&=z18WtYIFUSZ=-mIBoJmSK5X0Hx3~_*Mu!im`0G?5i;Flt*FYwpMpMUFC>z%&"
    ">AZPT|25Tm|@LF#{YXmXSAij1Cn7k5vdm$p)|HU4ZsfA#QOk5dZW3frZ@`h4Ku0hMta@!h7mVwma>D!WMlHud-KT"
    "KR}`YfiEfZw~ratk9R?J)we+6Ye`Fa{!{?V_R0Xiw|pl~<I_Oy{P5sFp{GNukS3pc$;O~d0af=u*`|~s<}&hI6O>"
    "+sjkoC(79Rt-K({e=RtS>?913$V<*jh%6B*04{8aFysa8OMJQvs=rD~X;yMfp_?uIMCf^Hc`?uJ`79!DvB=rCEfe"
    "JI%$Ul=F5fBng@k9W2}?<1{ahBvpl754iOGo(4Dl5I2JQX%?S3k<#%w1Od;jGpu@>5?*}cUUt_!9NPvc_!YS;C}6"
    "s53c|pSu0?4LIwnprOZklq5yaDkpW@fKLa`Gn*F1Im0o}X+}4tk{{3d-ajsQxOCiG}PW-5xq|iN9cypUU0qXi+hM"
    "s#U3Xx}&3M*Yhh2_q+osV)If^#Y`GPqL+|6)mjLEkd$v?U6#fT5J}o+|Ja3CmE~DKILq3hwI<>_chW=1S-+M}K_U"
    "s&J>nq%hHgRDj*)cP{edTo%SEzzGN$(&9b6=&v>~MQ+?g@3tIv-@SsX-0Yc4w%03d8KMuomf_<jg*^?W%+CAQ-C3"
    "UV@j|)*-`pvz+)7p$dBU#HbMs1J;SC4{4CquUV8mh-@PQ<&w&1&y3yuq4C@bv4d&`g(F9WzUlvkMf+cTZ~F5BvAL"
    "m;{R5!e`kDa<byF*&h$+Ep}z-W#e%KK9;O0sd^MV2VEQfcN%O+hdOf`XQEVV;)hdjXyfqUDPo%pIo6&v81fLI;=3"
    "!?^XD?r4_hE+ji_O5(rFooU0J{)LkL+@{6Uo;TM3%R#LXzHpvvARBaIDtYD?Ht&kq(f-3afe^ZF-qohpnQ7ZVl>!"
    "H~m<^*?kt8)8f2(Fa{7H%dey!*bS%qtC;W_wZz>4nWVof3idl~M-u?N&ZIahYA@lEAhNKd_gSn=5>QFYh^Y7kLfA"
    "Kw4qt5xv55@F|fLmjeNKx}}1Fm-`f!->MgS(F%xbN(B>7`#L%M2t2}4h!dByz|J=u3KN}R%f_=dg}1w3THC&rGOy"
    "Q9)o;En?<)E64F-e?8!v_`%shKnNc?>lD>F^E4A2_<j&9(+mkg0V3#Bl*hf?XUqEWvIY~!<(=|?WjN_P!ugR86D!"
    "1IR6Pf7JZDF`usQr5qaAuM$BD*I){QfA@L^eF7<TT;et4nI}Xan=g*SR+(~6EJ0nOZ?05;K8WEYYJnAPniB?KmfI"
    "8fW-5o;@RD)s{~$adS!_2WC=WYj;@eg!~~|V529R);jhVc*P~oYv2aWQPDufH#9M)xQGvknqzVv#>#~+?o88*8l="
    "W4zCBAFxuIJO?>7KX1%(H5RTk^I6UX0!q0)KNvVdAwi1<1}V!<~m3-BsQh@#=}f#{2OK?~Th@0CCosVd6HB!Z`iZ"
    "wnomj02;8DY&<2k3fvD7xViTv7ixF6C3?Hoof3gRU%>*s`z`|ak^Z$-FmeG3Y<y;?5c&EB!R}EuVPb}vr(+5`H`*"
    "1#P9vcyd35B5Qp4V7SbOh+9u9NSY8n1OStma&hgqBpxOEm-b~>5@eQ>Fglsr0e&+bE?qCQ^a7%yd*!ureruV%~;w"
    "ouB9%e|C=YdMr`9z+TxJ|FFBdBw=xB89{sz*2}SEtA0T`GKXMN(DPFK`Golw5sjby+Ve?Jv)KB+XaCa9~dh{KIrJ"
    "=2e6{+M1eb>Y%6?ob3`bH_^+h!#8Uwg<x;>cx&m*x8MyGtkBRjBSx*DsC8+gTba-aiau)!9ZbAjVE_`*1W%i;95Q"
    "x0)Ww6>?Yz3$^)0U0Q&uTw7V88<;g~j!?03x1OhOn{=0+FwlytYySTmpjLo!nj-zPvP~@Zy%W!Zv$ta*2Z*(+VSh"
    "OGhE`QgPRaLgCL#D6AeG3Z(aKFWJ)PlVMNxgT@BDwPzK4e=3+JPNTrsQ(Uxa{?Mbsf8O?EmkN;&ZaVoLGXxT2hHb"
    "Z#6orw$g{ZK**%j#HPnma&|H%;e`#YWd*vsl$R02D9!xa#Gv#0u76F!al^I%+a3imK)*e43Pz?+9#oo(pTQ<YzSS"
    "$Qo}0dd-zVR4nF;F?bWveRe4P;I3GUTjmCrsbyszVcBB>rb{VR}JSUd^z<3tILkS;(I~@cix0ic=@KER={7eR2ba"
    "kXl=Z~+R0DUy!dEBA>24~0xR!mDva~10OGVY0~X*b!!&WBEBG`DJl%Zg&&ZC;yVMqMr8!UzQ~9W?^;R!}(Jlxio?"
    "0nH*S!KGuf<r(%;->I|D+6Iy$_|#ycbyc(65u<zzeGnygq`bauAr^!4Me#VkraVP_jMUdlGnrt)zV1$<l1RPtK1r"
    "e9<y|8*42XU*$WSyDReZyXnv6K#ojZ`wP6?It%O`JSe14VB+;C1(=0WCb(y(Kl2-Z;Oh~K*2Y6l%jUXQ+xFpix|9"
    "BpZOjn)b2AFbqbY&FpQ~lI=T8}rzyxNO5P>_73l%00BDKuII7@!*eB>|gDnwokRY<e#;VZ1XYHPq>K(z{bFH^OL{"
    "{90u-l9?%;x}YiT|o+r+fSMC@sqOh&7DG=sGbDEA4k-{I|q34_r<!duH~0S{$=RHR8m&o+Yo@sN*Ug~5oIZVRFDE"
    "#7|bTOwfHj@3X|`lXbK;E8u(s~07A2GhO|%-Yl=&+rg*5RRZp^LtN%V8k7s$Pv}gF}n-s#NmpBNUp6NNf<PjBN*T"
    "{(Q*5eLB&<j9>s8?JB&T?cbx|a~wM*)NgbB1k;Tgj#e<b+rBhKfbkpMCH$8u}6zeLd|ddJ5;Y>GmdJh~8@XMPv<="
    "9NzNFV}xGKA>l821%RhI^<HN8h63(W+A@Uxr_AdWOVzRW0g?OudOAi}Rf`eE<=<Gcz3=}rd`1Vkz&(BU3~`-P2Dp"
    "4NL%)Vk$=2WA8P+t9rObORa36+J!8ZNWhHU&!r@y=3XPETtoe*?4oRIXI9AO^CHWCn|JThPm?g}S)))`ovLVAoDA"
    "fi98!~#n{hmxX~Rte)DWmI6(dxIIKSh7uV$q?5i{8as6whLm~_}Vk{dj3Oz-q|vQNBm^i(^M+B#b+tA`C2$#j|i7"
    "3*8;Cd2@x25L^azO3#6$p6~In@GVH1x1Zvp&&u4J>|84O&G5"
)


def normalize_text(text: str) -> str:
    """Оставляет только строчные латинские буквы a-z."""
    return "".join(ch for ch in text.lower() if "a" <= ch <= "z")


def _load_quadgrams() -> tuple[dict[str, float], float]:
    compressed = base64.b85decode(_QUADGRAMS_B85.encode("ascii"))
    raw = zlib.decompress(compressed).decode("ascii")
    table: dict[str, float] = {}
    for line in raw.splitlines():
        gram, score = line.split()
        table[gram] = float(score)
    floor = min(table.values()) - 0.5
    return table, floor


_QUADGRAMS, _QUADGRAM_FLOOR = _load_quadgrams()


def quadgram_score(text: str) -> float:
    """Оценка текста по тетраграммам: сумма log10 вероятностей."""
    text = normalize_text(text)
    if len(text) < 4:
        return 0.0
    table = _QUADGRAMS
    floor = _QUADGRAM_FLOOR
    return sum(table.get(text[i:i + 4], floor) for i in range(len(text) - 3))


def letter_frequency(text: str) -> dict[str, float]:
    """Относительные частоты букв a-z в нормализованном тексте (сумма = 1)."""
    text = normalize_text(text)
    total = len(text)
    counts = collections.Counter(text)
    if total == 0:
        return {ch: 0.0 for ch in ALPHABET}
    return {ch: counts.get(ch, 0) / total for ch in ALPHABET}


# ===========================================================================
# Шифр простой подстановки
# ===========================================================================

def _validate_substitution_key(key: str) -> str:
    key = key.lower()
    if len(key) != 26 or sorted(key) != list(ALPHABET):
        raise ValueError("Ключ подстановки должен быть перестановкой 26 букв a-z")
    return key


def substitution_encrypt(plaintext: str, key: str) -> str:
    """Шифрует текст простой подстановкой.

    key[i] — буква шифротекста для i-й буквы алфавита a..z.
    Входной текст предварительно нормализуется.
    """
    key = _validate_substitution_key(key)
    text = normalize_text(plaintext)
    return "".join(key[ord(ch) - 97] for ch in text)


def substitution_decrypt(ciphertext: str, key: str) -> str:
    """Расшифровывает текст простой подстановкой с тем же ключом."""
    key = _validate_substitution_key(key)
    inverse = {cipher_ch: plain_ch for plain_ch, cipher_ch in zip(ALPHABET, key)}
    text = normalize_text(ciphertext)
    return "".join(inverse[ch] for ch in text)


def _decryption_to_encryption_key(dec: list[int]) -> str:
    """Преобразует таблицу dec[код шифробуквы] = код открытой буквы в ключ."""
    enc = [0] * 26
    for cipher_index, plain_index in enumerate(dec):
        enc[plain_index] = cipher_index
    return "".join(chr(97 + x) for x in enc)


def _frequency_initial_decryption(ciphertext: str) -> list[int]:
    """Частотный анализ: начальная таблица расшифрования dec[шифр] = открытая.

    Буквы шифротекста сортируются по убыванию частоты (при равенстве — по
    алфавиту) и сопоставляются буквам ENGLISH_ORDER.
    """
    cipher = normalize_text(ciphertext)
    counts = collections.Counter(cipher)
    cipher_order = sorted(ALPHABET, key=lambda ch: (-counts.get(ch, 0), ch))
    dec = [0] * 26
    for cipher_ch, plain_ch in zip(cipher_order, ENGLISH_ORDER):
        dec[ord(cipher_ch) - 97] = ord(plain_ch) - 97
    return dec


class _SubstitutionScorer:
    """Быстрая инкрементальная оценка перестановок букв по тетраграммам.

    При обмене расшифровок двух букв шифротекста меняются только тетраграммы,
    содержащие позиции этих букв, поэтому дельту оценки можно вычислить
    без полного пересчёта текста.
    """

    def __init__(self, ciphertext: str) -> None:
        cipher = normalize_text(ciphertext)
        self.c = [ord(ch) - 97 for ch in cipher]
        self.n = len(self.c)
        self.positions: list[list[int]] = [[] for _ in range(26)]
        for index, symbol in enumerate(self.c):
            self.positions[symbol].append(index)

    def full_score(self, dec: list[int]) -> float:
        if self.n < 4:
            return 0.0
        pbytes = bytes(97 + dec[symbol] for symbol in self.c)
        table = _QUADGRAMS
        floor = _QUADGRAM_FLOOR
        return sum(
            table.get(pbytes[i:i + 4].decode("ascii"), floor)
            for i in range(self.n - 3)
        )

    def swap_delta(self, dec: list[int], x: int, y: int, apply: bool = False) -> float:
        """Изменение оценки при обмене dec[x] и dec[y]; apply=True применяет обмен."""
        ax, ay = dec[x], dec[y]
        if ax == ay:
            return 0.0

        c = self.c
        n = self.n
        affected: set[int] = set()
        for positions in (self.positions[x], self.positions[y]):
            for position in positions:
                lo = max(0, position - 3)
                hi = min(position, n - 4)
                for start in range(lo, hi + 1):
                    affected.add(start)

        if not affected:
            if apply:
                dec[x], dec[y] = ay, ax
            return 0.0

        table = _QUADGRAMS
        floor = _QUADGRAM_FLOOR
        old_score = 0.0
        new_score = 0.0
        for start in affected:
            old_chars = []
            new_chars = []
            for offset in range(4):
                symbol = c[start + offset]
                plain_old = dec[symbol]
                if symbol == x:
                    plain_new = ay
                elif symbol == y:
                    plain_new = ax
                else:
                    plain_new = plain_old
                old_chars.append(97 + plain_old)
                new_chars.append(97 + plain_new)
            old_score += table.get(bytes(old_chars).decode("ascii"), floor)
            new_score += table.get(bytes(new_chars).decode("ascii"), floor)

        if apply:
            dec[x], dec[y] = ay, ax
        return new_score - old_score


def _substitution_hill_climb(
    scorer: _SubstitutionScorer,
    dec: list[int],
    max_iterations: int = 200,
) -> tuple[float, list[int]]:
    """Локальный поиск: на каждом шаге выбирается лучший обмен двух букв."""
    dec = dec[:]
    score = scorer.full_score(dec)
    for _ in range(max_iterations):
        best_delta = 1e-9
        best_pair: Optional[tuple[int, int]] = None
        for x in range(26):
            for y in range(x + 1, 26):
                delta = scorer.swap_delta(dec, x, y)
                if delta > best_delta:
                    best_delta = delta
                    best_pair = (x, y)
        if best_pair is None:
            break
        scorer.swap_delta(dec, best_pair[0], best_pair[1], apply=True)
        score += best_delta
    return score, dec


def frequency_analysis_attack(
    ciphertext: str,
    *,
    restarts: int = 4,
    seed: int = 0,
) -> str:
    """Криптоанализ простой подстановки; возвращает ключ шифрования (26 букв).

    Частотный анализ даёт начальную таблицу; затем выполняются restarts
    попыток локального улучшения по тетраграммам (первая — из частотной
    таблицы, остальные — из небольших случайных возмущений её перестановок).
    Детерминированность обеспечивается фиксированным seed.
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if restarts < 1:
        raise ValueError("restarts должно быть не меньше 1")

    scorer = _SubstitutionScorer(cipher)
    initial_dec = _frequency_initial_decryption(cipher)
    best_score, best_dec = _substitution_hill_climb(scorer, initial_dec)

    rng = random.Random(seed)
    for _ in range(restarts - 1):
        candidate = initial_dec[:]
        # Небольшое возмущение частотной таблицы: 2-4 случайных обмена.
        for _ in range(rng.randint(2, 4)):
            x, y = rng.sample(range(26), 2)
            candidate[x], candidate[y] = candidate[y], candidate[x]
        score, improved = _substitution_hill_climb(scorer, candidate)
        if score > best_score:
            best_score, best_dec = score, improved

    return _decryption_to_encryption_key(best_dec)


# ===========================================================================
# Шифр Виженера
# ===========================================================================

def _prepare_vigenere_key(key: str) -> str:
    prepared = normalize_text(key)
    if not prepared:
        raise ValueError("Ключ Виженера должен содержать латинские буквы")
    return prepared


def _vigenere_process(text: str, key: str, encrypt: bool) -> str:
    text = normalize_text(text)
    key = _prepare_vigenere_key(key)
    m = len(key)
    key_shifts = [ord(ch) - 97 for ch in key]
    result = []
    for index, ch in enumerate(text):
        shift = key_shifts[index % m]
        if not encrypt:
            shift = -shift
        result.append(chr(97 + (ord(ch) - 97 + shift) % 26))
    return "".join(result)


def vigenere_encrypt(plaintext: str, key: str) -> str:
    """Шифрует нормализованный текст шифром Виженера."""
    return _vigenere_process(plaintext, key, encrypt=True)


def vigenere_decrypt(ciphertext: str, key: str) -> str:
    """Расшифровывает текст шифра Виженера."""
    return _vigenere_process(ciphertext, key, encrypt=False)


# ---------------------------------------------------------------------------
# Индекс совпадений и оценка длины ключа
# ---------------------------------------------------------------------------

def index_of_coincidence(text: str) -> float:
    """Индекс совпадений (IC) = sum f_i(f_i-1) / (n(n-1)).

    Для n < 2 возвращает 0.0. Текст предварительно нормализуется.
    """
    text = normalize_text(text)
    n = len(text)
    if n < 2:
        return 0.0
    counts = collections.Counter(text)
    numerator = sum(count * (count - 1) for count in counts.values())
    return numerator / (n * (n - 1))


def ic_by_key_length(ciphertext: str, max_key_length: int = 20) -> dict[int, float]:
    """Средний IC столбцов letters[i::m] для m = 1..min(max_key_length, len)."""
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if max_key_length < 1:
        raise ValueError("max_key_length должно быть не меньше 1")
    limit = min(max_key_length, len(cipher))
    result: dict[int, float] = {}
    for m in range(1, limit + 1):
        columns = [cipher[i::m] for i in range(m)]
        result[m] = sum(index_of_coincidence(column) for column in columns) / m
    return result


def estimate_key_length(
    ciphertext: str,
    max_key_length: int = 20,
    *,
    tolerance: float = 0.006,
    min_ic: float = 0.055,
) -> int:
    """Оценивает длину ключа Виженера по индексу совпадений.

    Вычисляется средний IC для каждого m. Порог = max(min_ic, best_ic - tolerance),
    где best_ic — максимальный средний IC. Возвращается наименьшее m,
    преодолевшее порог (это отсекает кратные длины вроде 2m, 3m); если таких
    нет, возвращается m с максимальным IC.
    """
    ics = ic_by_key_length(ciphertext, max_key_length)
    best_ic = max(ics.values())
    threshold = max(min_ic, best_ic - tolerance)
    for m in sorted(ics):
        if ics[m] >= threshold:
            return m
    return max(ics, key=ics.get)


# ---------------------------------------------------------------------------
# Взаимный индекс совпадений и относительные сдвиги
# ---------------------------------------------------------------------------

def mutual_index_of_coincidence(column_a: str, column_b: str) -> float:
    """Взаимный индекс совпадений: sum f_i(a) g_i(b) / (n_a n_b).

    Равен вероятности того, что случайно выбранная буква первого столбца
    совпадёт со случайно выбранной буквой второго столбца.
    """
    a = normalize_text(column_a)
    b = normalize_text(column_b)
    if not a or not b:
        return 0.0
    counts_a = collections.Counter(a)
    counts_b = collections.Counter(b)
    numerator = sum(counts_a[ch] * counts_b[ch] for ch in ALPHABET)
    return numerator / (len(a) * len(b))


def mutual_ic_by_shift(column_a: str, column_b: str) -> list[float]:
    """MIC(column_a, column_b - s) для s = 0..25 (сдвиг букв влево на s)."""
    a = normalize_text(column_a)
    b = normalize_text(column_b)
    if not a or not b:
        return [0.0] * 26
    b_indices = [ord(ch) - 97 for ch in b]
    result = []
    for shift in range(26):
        shifted = "".join(chr(97 + (value - shift) % 26) for value in b_indices)
        result.append(mutual_index_of_coincidence(a, shifted))
    return result


def relative_shift(column_a: str, column_b: str) -> int:
    """Находит s из 0..25, максимизирующий MIC(column_a, column_b - s).

    Для столбцов 0 и j шифротекста Виженера максимум достигается при
    s = (K_j - K_0) mod 26, то есть даёт относительный сдвиг ключа.
    """
    values = mutual_ic_by_shift(column_a, column_b)
    best_shift = 0
    best_value = values[0]
    for shift in range(1, 26):
        if values[shift] > best_value:
            best_value = values[shift]
            best_shift = shift
    return best_shift


def recover_vigenere_relative_shifts(ciphertext: str, key_length: int) -> list[int]:
    """Возвращает deltas[j] = (K_j - K_0) mod 26, deltas[0] = 0."""
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if not 1 <= key_length <= len(cipher):
        raise ValueError("Длина ключа должна быть от 1 до длины шифротекста")
    columns = [cipher[i::key_length] for i in range(key_length)]
    deltas = [0]
    for j in range(1, key_length):
        deltas.append(relative_shift(columns[0], columns[j]))
    return deltas


# ---------------------------------------------------------------------------
# Перебор ключей с фиксированными относительными сдвигами
# ---------------------------------------------------------------------------

def _key_from_base(base: int, deltas: list[int]) -> str:
    return "".join(chr(97 + (base + delta) % 26) for delta in deltas)


def bruteforce_base_keys(ciphertext: str, deltas: list[int]) -> list[dict[str, object]]:
    """Перебирает все 26 ключей, согласованных с относительными сдвигами.

    Ключ-кандидат для base = K_0: K_j = (base + deltas[j]) mod 26.
    Возвращает все 26 кандидатов, отсортированных по убыванию тетраграммной
    оценки расшифрованного текста.
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if not deltas or deltas[0] % 26 != 0:
        raise ValueError("deltas[0] должен быть равен 0")

    candidates: list[dict[str, object]] = []
    for base in range(26):
        key = _key_from_base(base, deltas)
        plaintext = vigenere_decrypt(cipher, key)
        score = quadgram_score(plaintext)
        candidates.append({
            "base": chr(97 + base),
            "key": key,
            "plaintext": plaintext,
            "score": score,
        })
    candidates.sort(key=lambda item: float(item["score"]), reverse=True)
    return candidates


def vigenere_crack(ciphertext: str, max_key_length: int = 20) -> dict[str, object]:
    """Криптоанализ шифра Виженера.

    Возвращает словарь:
      key               — восстановленный ключ;
      plaintext         — расшифрованный текст;
      key_length        — оценённая длина ключа;
      deltas            — относительные сдвиги (K_j - K_0) mod 26;
      ic_by_length      — средние IC для длин 1..max_key_length;
      base_key_scores   — оценки всех 26 ключей-кандидатов (base -> score);
      best_candidates   — первые 5 кандидатов (словари base/key/score/plaintext);
      candidates_tested — число перебранных ключей (26).
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    ics = ic_by_key_length(cipher, max_key_length)
    key_length = estimate_key_length(cipher, max_key_length)
    deltas = recover_vigenere_relative_shifts(cipher, key_length)
    candidates = bruteforce_base_keys(cipher, deltas)

    base_key_scores: dict[str, float] = {}
    for candidate in candidates:
        base_key_scores[str(candidate["base"])] = float(candidate["score"])

    best = candidates[0]
    return {
        "key": best["key"],
        "plaintext": best["plaintext"],
        "key_length": key_length,
        "deltas": deltas,
        "ic_by_length": ics,
        "base_key_scores": base_key_scores,
        "best_candidates": candidates[:5],
        "candidates_tested": len(candidates),
    }


# ===========================================================================
# Демонстрация и самопроверка
# ===========================================================================

_DEMO_PLAINTEXT = (
    "atentofexemptionfromanypossiblechargeofvulgaritywouldgoforemmaitisthe"
    "largerthemorevariedthemorepopulartheauthorhadbythetimeofitscomposition"
    "seenrathermoreoftheworldandhadimprovedhergeneralthoughnothermostpeculiar"
    "andcharacteristicdialoguesuchfiguresasmissbatesastheeltonscannotbutunite"
    "thesuffragesofeverybodyontheotherhandiformypartdeclareforprideand"
    "prejudiceunhesitatinglyitseemstomethemostperfectthemostcharacteristic"
    "themosteminentlyquintessentialofitsauthorsworksandforthiscontentionin"
    "suchnarrowspaceasispermittedtomeiproposeheretoshowcauseinthefirstplace"
    "thebookitmaybebarelynecessarytoremindthereaderwasinitsfirstshape"
    "writtenveryearlysomewhereaboutwhenmissaustenwasbarelytwentyonethoughit"
    "wasrevisedandfinishedatchawtonsomefifteenyearslaterandwasnotpublished"
    "tillonlyfouryearsbeforeherdeathidonotknowwhetherinthiscombinationofthe"
    "freshandvigorousprojectionofyouthandthecriticalrevisionofmiddlelife"
    "theremaybetracedthedistinctsuperiorityinpointofconstructionwhichasit"
    "seemstomeitpossessesoveralltheothers"
)


def _demo() -> None:
    print("Задание 2. Криптоанализ простой подстановки и шифра Виженера.")

    # Проверка нормализации.
    assert normalize_text("Hello, World! 123 — Привет!") == "helloworld"
    assert len(_QUADGRAMS) == 2000
    english_sample = "thequickbrownfoxjumpsoverthelazydog"
    random_sample = "qzxvbnmplkjhgfdsawertyuiop"
    assert (quadgram_score(english_sample) / (len(english_sample) - 3) >
            quadgram_score(random_sample) / (len(random_sample) - 3))

    # ----- Простая подстановка -----
    plaintext = normalize_text(_DEMO_PLAINTEXT)
    substitution_key = "qwertyuiopasdfghjklzxcvbnm"
    sub_ciphertext = substitution_encrypt(plaintext, substitution_key)
    assert substitution_decrypt(sub_ciphertext, substitution_key) == plaintext
    recovered_key = frequency_analysis_attack(sub_ciphertext)
    recovered_plaintext = substitution_decrypt(sub_ciphertext, recovered_key)
    assert recovered_plaintext == plaintext, "Подстановка восстановлена не полностью"
    frequencies = letter_frequency(sub_ciphertext)
    top_cipher = sorted(ALPHABET, key=lambda ch: (-frequencies[ch], ch))[:8]
    print("  Простая подстановка:")
    print("    самые частые буквы шифротекста:", "".join(top_cipher))
    print("    исходный ключ:  ", substitution_key)
    print("    найденный ключ: ", recovered_key)
    print(f"    текст восстановлен полностью ({len(plaintext)} букв)")

    # ----- Шифр Виженера -----
    vigenere_key = "cryptography"
    vig_ciphertext = vigenere_encrypt(plaintext, vigenere_key)
    assert vigenere_decrypt(vig_ciphertext, vigenere_key) == plaintext

    result = vigenere_crack(vig_ciphertext, max_key_length=20)
    assert result["key_length"] == len(vigenere_key), result["key_length"]
    assert result["key"] == vigenere_key, result["key"]
    assert result["plaintext"] == plaintext
    assert result["candidates_tested"] == 26
    plain_ic = index_of_coincidence(plaintext)
    assert plain_ic > RANDOM_IC
    # Для одинаковых строк MIC = (IC * (n - 1) + 1) / n.
    expected_mic = (plain_ic * (len(plaintext) - 1) + 1.0) / len(plaintext)
    assert abs(mutual_index_of_coincidence(plaintext, plaintext) - expected_mic) < 1e-12

    ic_small = result["ic_by_length"]
    print("  Шифр Виженера:")
    print("    средний IC по длинам (1..20):")
    for m in sorted(ic_small):
        marker = " <-- выбрано" if m == result["key_length"] else ""
        if m <= 14 or m == result["key_length"]:
            print(f"      m={m:2d}: {ic_small[m]:.4f}{marker}")
    print("    длина ключа:", result["key_length"])
    print("    относительные сдвиги:", result["deltas"])
    print("    ключ:", result["key"])
    scores = result["base_key_scores"]
    best_two = sorted(scores.items(), key=lambda item: item[1], reverse=True)[:2]
    print(f"    лучшее основание: '{best_two[0][0]}' (оценка {best_two[0][1]:.1f}); "
          f"следующее: '{best_two[1][0]}' ({best_two[1][1]:.1f})")
    print(f"    перебрано ключей: {result['candidates_tested']}; "
          "текст восстановлен полностью")
    print("  Все проверки задания 2 пройдены.")


if __name__ == "__main__":
    _demo()
