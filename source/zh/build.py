from pathlib import Path
from subprocess import run
import re, os, sys, shutil
os.chdir(Path(__file__).resolve().parent)
tex_only = '--tex-only' in sys.argv
plans={
 'Large-Z-Exchange-CN':('中性大原子的球对称基态密度与交换修正',[
 ('问题与主命题','opening'),('S　球对称密度的约束搜索','search'),('E　全局谱超额','energy'),('O　屏蔽区的带权比较','outer'),
 ('O、Y　同密度比较与远尾','tail'),('W　两个二次余项','quadratic'),('L　费米面的一阶抵消','linear'),
 ('R　定密度变分','radial'),('P　径向应力与势差','stress'),('J　共同径向势与交换积分','angular'),
 ('M　零模的局部质量','mass'),('G　系综修正','merge'),
 ('B1　固定紧区','local'),('B2　库仑内环与求和','core'),('B3　零能轨道积分','kepler'),('结论','finish')]),
}
for fn in ([a for a in sys.argv[1:] if a != '--tex-only'] or list(plans)):
    title,contents=plans[fn]
    tex=Path('preamble.txt').read_text(encoding='utf-8')
    if 'pdftitle={'+title+'}' not in tex:
        raise ValueError("Plan and PDF title disagree")
    for i,(head,lst) in enumerate(contents):
        src='\n\n'.join(Path(n+'.md').read_text(encoding='utf-8') for n in lst.split())
        src=src.replace('；','。').replace(r'\boldsymbol1',r'\mathbf{1}').replace(r'\boldsymbol 1',r'\mathbf{1}').replace(r'\mathscr',r'\mathcal').replace(r'\fint',r'\frac1{4\pi}\int')
        if i and lst!='tail': tex+=r'\clearpage'+'\n'
        if lst=='tail': tex+=r'\vspace{12pt}'+'\n'
        tex+=r'\phantomsection\label{chap:'+lst+'}\n'
        tex+=r'\renewcommand{\parthead}{'+head.replace('　',r'\quad ')+ '}\n'
        latex=run(['pandoc','-f','markdown','-t','latex','--wrap=none'],input=src,encoding='utf-8',stdout=-1,check=True).stdout
        latex=latex.replace(r'\section{三个可单独',r'\clearpage\section{三个可单独')
        for pattern in ['3　余下的外环','6　精确交换','三　用最外环']:
            latex=latex.replace(r'\subsection{'+pattern,r'\clearpage\subsection{'+pattern)
        if lst=='opening':
            latex+=r'''
\subsection{页码索引}
\begingroup\small
\newcommand{\navlink}[2]{\hyperref[chap:#1]{#2\hfill\pageref*{chap:#1}}}
\noindent\begin{minipage}[t]{0.45\linewidth}
\navlink{search}{S\quad 固定粒子数的约束搜索}\\
\navlink{energy}{E\quad 全局谱超额与局部引理}\\
\navlink{outer}{O\quad 屏蔽区带权变分}\\
\navlink{tail}{Y\quad 远尾}\\
\navlink{quadratic}{W\quad 窄谱窗与二次余项}\\
\navlink{linear}{L\quad 一阶抵消}\\
\navlink{radial}{R\quad 局部势与系综交换}\\
\navlink{stress}{P\quad 控制径向势差}
\end{minipage}\hfill
\begin{minipage}[t]{0.45\linewidth}
\navlink{angular}{J\quad 局部 Bessel 界}\\
\navlink{mass}{M\quad 零模质量}\\
\navlink{merge}{G\quad 系综余项求和}\\
\navlink{local}{B1\quad 固定区的对数项}\\
\navlink{core}{B2\quad 内环与屏蔽通量}\\
\navlink{kepler}{B3\quad Kepler 积分}\\
\navlink{finish}{结论与梯度展开的比较}
\end{minipage}
\endgroup
'''
        tex+=re.sub(r'\\label\{[^}]*\}', '',latex)+'\n'
    Path(fn+'.tex').write_text(tex+r'\end{document}'+'\n',encoding='utf-8',newline='\n')
    if tex_only:
        continue
    if os.environ.get('USE_XELATEX') or not shutil.which('tectonic'):
        for it in range(2):
            run(['xelatex','-interaction=nonstopmode','-halt-on-error',fn+'.tex'],check=True)
    else:
        run(['tectonic','-X','compile',fn+'.tex',*(['--only-cached'] if os.environ.get('TECTONIC_OFFLINE') else []),'--keep-logs'],check=True)
