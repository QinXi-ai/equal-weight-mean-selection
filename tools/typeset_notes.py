"""Generate the TeX for the Chinese technical reference from the archived notes.

Run at the root with a new output directory outside this extraction.
    python -B tools/typeset_notes.py ../notes-output
Compile mathematical-notes-zh.tex with XeLaTeX three times from there.
No network, external data, shell escape or nonstandard Python module is used.
The manuscript and the shorter reading guide have independent TeX sources.
"""
import argparse
import collections
import json
import re
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
VERIFY=ROOT/'verify'
HERE=ROOT/'tools'
PARTS='ABCDE'
PART_TITLES=('全表证明与分区入口','极值结构与分支比较','低维、小预算与有限表',
             '高维区间与舍入构造','辅助引理与早期充分界')
PART_GUIDE=(
    '先读全表公式、共同约化和九维例子，再按索引定位所需的区间证明。',
    '查看正单纯形起点、并列、取等条件的早期推导与投影推论。',
    '追踪固定维数或固定预算的无穷段，以及有限部分的参数化方法。',
    '从连续区域、例外组到剩余方差。连同第一编的两处校勘阅读。',
    '按题名检索其他判据和专门构造。各篇的充分条件有各自的适用范围。')
NAV=r'\renewcommand{\navtitle}{%s}\renewcommand{\navnote}{%s}\renewcommand{\navgroup}{%s}'
previous=r'\renewcommand{\navprev}{%s}\renewcommand{\navnext}{%s}'
FILE=re.compile(r'\[([^\[\]\n]+)\]\(((?:https://|(?:\.\./)*[\w.-]+[/.])[^)\s]+)\)')
INLINE=re.compile(r'\x60([^\x60]*?)\x60|\$([^$]+)\$|\*\*([^*\n]+?)\*\*|'+FILE.pattern)
ESC={'#':r'\#','%':r'\%','&':r'\&','_':r'\_','{':r'\{','}':r'\}',
     '$':r'\$', '~':r'\textasciitilde{}','^':r'\textasciicircum{}',
     '\\':r'\textbackslash{}','−':'$-$','≤':r'$\le$','　':r'\quad '}
TAG=re.compile(r'\\tag\{([0-9]+)\}')
# These displays contain long lists of definitions. Break only at an
# existing spacing command between expressions, preserving the formula.
WRAP=set("""A26.e000 D09.e018 D09.e001 E08.e003 A11.e008 C09.e025 A20.e037
 A14.e041 D04.e014 A22.e001 A16.e276 A21.e003 A16.e230 A14.e152 A16.e284
 E41.e002 D21.e004 E29.e024 A16.e260 D09.e004 D06.e003 E02.e003 E17.e001
 A14.e097 E30.e010 A16.e151 A14.e000""".split())
# Keep short conclusions with their derivations. These settings change
# leading and paragraph glue only. The adjacent chapters retain the default.
COMPACT={'A05':(.994,1.65),'A17':(1.025,2.3),'A24':(1.015,2.1),
         'B04':(1.005,2.0),'C01':(1.018,2.15),'E06':(.988,1.7),
         'E16':(1.035,2.65),'E24':(.970,1.15),'E29':(1.036,2.6),
         'E30':(1.024,2.45)}
file_id={}
linked=collections.defaultdict(list)
docs={}
parts={}
eqs={}
tables={}
bookmarks={}
messages=[]


def esc(s):
    return ''.join(ESC.get(c,c) for c in s)


def mono(s):
    pieces=re.split('([_./,+-])',s)
    return r'\codefont{'+''.join(esc(t)+(r'\allowbreak{}' if i%2 else '')
            for i,t in enumerate(pieces))+'}'


def inline(s, key):
    out=[]
    pos=0
    for m in INLINE.finditer(s):
        out.append(esc(s[pos:m.start()]).replace('COLT\\_FRACTION',r'COLT\_\allowbreak FRACTION'))
        code,math,bold,label,path=m.groups()
        if code is not None:
            out.append(mono(code))
        elif math is not None:
            math=math.replace(r'\mathrm{候选}',r'\text{候选}')
            math=math.replace('),(',r'),\allowbreak(')
            math=re.sub(r'(?<=\d),(?=\d{4,})',r',\\allowbreak ',math)
            math=re.sub(r'^(\d{17,})/(\d{15,})$',r'\\tfrac{\1}{\2}',math)
            math=re.sub(r'(?<=\d)/(?=\d{10,})',r'/\\allowbreak ',math)
            if len(math)>42:math=math.replace(r',\ ',r',\allowbreak\ ')
            if ', ' in math:
                math=math.replace(', ',r',\allowbreak ')
            out.append(r'\allowbreak $'+math+'$')
        elif bold is not None:
            out.append(r'{\sffamily\bfseries '+inline(bold,key)+'}')
        elif path:
            if path.startswith('https://'):
                out.append(r'\href{'+path+'}{'+inline(label,key)+'}')
            elif path in docs:
                out.append(r'\safejump{'+docs[path][0]+'}{'+inline(label,key)+'}')
            elif path=='../NOTES_ZH.md':
                out.append(r'\safejump{home}{'+inline(label,key)+'}')
            else:
                assert (VERIFY/path).is_file() and (VERIFY/path).resolve().is_relative_to(ROOT),path
                code=file_id.setdefault(path,'F%03d'%(len(file_id)+1))
                if key not in linked[path]:linked[path].append(key)
                out.append(r'\filejump{'+code+'}{'+inline(label,key)+'}')
        pos=m.end()
    out.append(esc(s[pos:]))
    result=''.join(out)
    if (r'\$' in result and 'COLT' not in result) or '**' in result:
        messages.append((key, 'inspect literal markup',s[:180]))
    return result


def toc_text(title):
    s=FILE.sub(r'\1',title)
    s=re.sub(r'\\(?:mathbb|mathbf|mathrm|mathsf|mathcal|operatorname|left|right|Big|big)\b','',s)
    for a,b in [('le','≤'),('ge','≥'),('infty','∞'),('to','→'),('Delta','Δ'),('rho','ρ'),('theta','θ'),
                ('lambda','λ'),('tau','τ'),('beta','β'),('eta','η'),('epsilon','ε'),('alpha','α'),('gamma','γ')]:
        s=re.sub(r'\\'+a+r'\b',b,s)
    s=re.sub(r'[{}\\$^_*~\x60]','',s).strip()
    return s.replace('&',r'\&').replace('#',r'\#').replace('%',r'\%')


def bookmark(level,name,title):
    assert name not in bookmarks
    bookmarks[name]=toc_text(title)
    return r'\pdfbookmark[%s]{%s}{mark.%s}'%(level,bookmarks[name],name)


def load_index():
    index=(ROOT/'NOTES_ZH.md').read_text(encoding='utf8')
    groups=index.split('\n## ')[2:]
    assert len(groups)==len(PARTS)
    for part,txt in zip(PARTS,groups,strict=True):
        names=re.findall(r'(?m)^- \[.*?\]\(verify/([\w.-]+\.md)\)$',txt)
        assert names
        parts[part]=names
        for ix,file in enumerate(names,1):
            data=(VERIFY/file).read_text(encoding='utf8')
            title,body=data.split('\n',1)
            assert title.startswith('# ') and file not in docs
            docs[file]=(part+format(ix,'02d'),title[2:],body.splitlines())
    assert set(docs)=={p.name for p in VERIFY.glob('*.md')} and len(docs)==119


def intro():
    out=[r'\thispagestyle{start}\point{home}',bookmark(0,'home','总览与阅读次序'),
        r'\kicker{等权均值选择\quad 版本 3.0\quad 计算机辅助证明}',
        r'\vspace{5pt}{\sffamily\bfseries\fontsize{25}{31}\selectfont 中文数学附录\par}',
        r'\vspace{4pt}本册把证明包中的 119 篇技术说明按主题合排，便于在一道不等式、一份计数律和它的核验程序之间来回查阅。第一次阅读请先看英文稿，或同目录的十一页中文导读 \texttt{reader-zh.pdf}。\par',
        r'\sect{先追一格，再看全表}',
        r'从 \safejump{A06}{九维选四点} 开始。前一半处理至多一个目标超过 $2/5$ 的情形，后一半把多个大目标分摊到有限个系数上。两部分共核验 $30\,874$ 份计数律。再看 \safejump{A02}{共同驻点条件} 与 \safejump{A01}{合表证明}，区分固定整数对的论证和整张表的覆盖。\par',
        r'\sect{五编目录}']
    for i,part in enumerate(PARTS):
        out.append(r'\par\addvspace{5pt}\noindent\makebox[2.1em][l]{\sffamily\bfseries\color{sea}'+part+r'}'
                   r'{\sffamily\bfseries\hyperlink{cat'+part+'}{'+PART_TITLES[i]+'}}'
                   r'\hfill{\sffamily\smallfont\color{mute}'+str(len(parts[part]))+r' 篇\qquad 第 \pageref*{cat'+part+r'} 页}\par')
        out.append(r'{\indexfont\color{mute}\leftskip=2.3em '+PART_GUIDE[i]+r'\par}')
    out.extend([r'\sect{怎样使用本册}',
      r'\textcolor{sea}{绿色文字}跳到本册内的数学说明。页眉可返回本篇开头、本编目录或总览。'
      r'\textcolor{fileblue}{蓝色文字}对应\filejump{files}{文件索引}中的程序、记录或数据，外部文献链接则打开相应网页。文件名以证明包的 \texttt{verify} 目录为起点。\par',
      r'各篇保留局部记号和编号。历史试算只说明当时的子问题。关于共同中心和偏移层分母，请使用'
      r'\safejump{'+docs['REVIEW_CENTERED_ZH.md'][0]+r'}{现行中心选择}和'
      r'\safejump{'+docs['universal_high_center_ZH.md'][0]+r'}{余组中心化校勘}。'
      r'全参数数值的短证明和完整取等分类见英文稿，二者使用外部球面舍入定理。\par',
      r'\vfill\hairline{\smallfont\color{mute}本册用于检索。各篇对应的 Markdown 源文件及可复制命令随包保存。'
      r'复算采用根目录下的 \texttt{reproduce.py}，适用范围见 \texttt{PROOF\_GUIDE.md}。\par}'])
    return '\n'.join(out)


def contents(part):
    i=PARTS.index(part)
    files=parts[part]
    npages=(len(files)+24)//25
    width=(len(files)+npages-1)//npages
    out=[]
    for block in range(npages):
        title=PART_TITLES[i]
        title2=title if npages==1 else title+'  '+str(block+1)+' / '+str(npages)
        label='cat'+part
        out.extend([r'\clearpage\thispagestyle{catalogue}',NAV%('中文数学附录','home',label)])
        if block==0:
            out.extend([r'\point{'+label+'}',bookmark(0,label,part+' '+title)])
        out+=[r'\kicker{第 '+part+r' 编\quad 篇目与页码}',r'\titlefont{'+title2+r'}',
              r'{\color{mute}\indexfont '+PART_GUIDE[i]+r'\par}\hairline',r'\begingroup\indexfont']
        for name in files[block*width:(block+1)*width]:
            tag,txt,_=docs[name]
            out.append(r'\doccard{'+tag+'}{'+tag+'}{'+esc(txt)+'}')
        out+=[r'\endgroup\vfill\hairline',r'{\indexfont\color{mute}各篇标题和页码均可点击。'
              r'书签列出本编各篇及原有小节。页脚的上一篇和下一篇按此顺序跳转。\par}']
    return '\n'.join(out)


def cells(line):
    items=[]
    math=False
    last=1
    for i,c in enumerate(line):
        if c=='$':math=not math
        if i and c=='|' and not math and line[i-1]!='\\':
            items.append(line[last:i].strip())
            last=i+1
    assert not math and last==len(line),line
    return items


def chart(raw,key,index):
    name=f'{key}.t{index:02d}'
    rows=[cells(l) for l in raw]
    n=len(rows[0])
    assert n>=2 and all(len(r)==n for r in rows), (key,index,rows[0],list(map(len,rows)))
    assert all(re.fullmatch(r':?-+:?',s) for s in rows[1]),rows[1]
    alignment=rows.pop(1)
    def cost(x):
        x=FILE.sub(r'\1',x)
        return sum(1 if ord(c)>127 else .48 for c in re.sub(r'\\[a-zA-Z]+','Q',x))
    estimates=[max(cost(c) for c in cols) for cols in zip(*rows)]
    wrap=n<=5 and max(estimates)>17
    if wrap:
        weights=[max(4.0,k**.84) for k in estimates]
        widths=[u/sum(weights) for u in weights]
        fmt=''.join(r'>{\raggedright\arraybackslash}p{%.5f\dimexpr\linewidth-%dpt\relax}'%(w,6*(n-1)) for w in widths)
    else:
        fmt=''.join('r' if a.endswith(':') else ('l' if j==0 else 'c') for j,a in enumerate(alignment))
    out=[r'\begin{tabular}{@{}'+fmt+r'@{}}\toprule']
    for j,row in enumerate(rows):
        vals=[inline(t,key) for t in row]
        if j==0:
            vals=[r'{\sffamily\color{sea}'+t+'}' for t in vals]
        out.append(' & '.join(vals)+r' \\'+(r' \midrule' if not j else ''))
    out.append(r'\bottomrule\end{tabular}')
    tables[name]=[wrap,len(rows),n,raw[0]]
    return r'\chart{'+name+'}{%\n'+'\n'.join(out)+'% \n}'


def equation(lines,key,number):
    ref=f'{key}.e{number:03d}'
    formula='\n'.join(lines).strip()
    assert formula and ref not in eqs
    eqs[ref]=formula
    tags=TAG.findall(formula)
    assert len(tags)<=1
    expr=TAG.sub('',formula).strip().replace(r'\begin{split}',r'\begin{aligned}').replace(
        r'\end{split}',r'\end{aligned}')
    expr='\n'.join(line for line in expr.splitlines() if line.strip())
    expr=expr.replace(r'{\rm 候选}',r'\text{候选}').replace(r'\mathrm{活跃}',r'\text{活跃}')
    expr=expr.replace(r'{p_i\over\lambda y_i}',r'\frac{p_i}{\lambda y_i}').replace(
        r'{\mathcal T\over P_x}',r'\frac{\mathcal T}{P_x}')
    expr=re.sub(r'\{([^{}]+?)\\choose ([^{}]+?)\}',r'\\binom{\1}{\2}',expr)
    expr=expr.replace('\\begin{aligned}\n [','\\begin{aligned}\n \\relax [')
    if ref in WRAP:
        assert r'\begin' not in expr,ref
        splits=[m for m in re.finditer(r'\\q?quad\b',expr)
                if expr[:m.start()].count('{')==expr[:m.start()].count('}')
                and expr[:m.start()].count(r'\left')==expr[:m.start()].count(r'\right')]
        assert splits,ref
        m=min(splits,key=lambda z:abs(z.start()-len(expr)*.49))
        expr=(r'\begin{gathered}'+expr[:m.start()].strip()+r'\\[1pt]'+
              expr[m.end():].strip()+r'\end{gathered}')
    if ref in ('A16.e342','E30.e015'):
        expr=expr.replace('{aligned}','{gathered}').replace(',&',r',\quad ').replace('&','')
        if ref=='A16.e342':
            expr=expr.replace(r',\qquad',r',\\[1pt]')
    if ref=='D08.e002':
        expr=expr.replace(r'\sigma A,\quad',r'\sigma A,\\[1pt]')
    if ref=='A16.e114':
        expr=expr.replace(r'\sqrt{\sigma},\quad',r'\sqrt{\sigma},\\[1pt]').replace(
            r'\tau_-,\quad',r'\tau_-,\\[1pt]')
    if ref=='D02.e014':
        expr=expr.replace(r'Y_i^2,\quad',r'Y_i^2,\\[1pt]')
    if ref=='A16.e207':
        expr=expr.replace(r'\frac{\sqrt',r'\frac{\begin{gathered}\sqrt').replace(
            r'       -2z',r'\\[-2pt] -2z').replace(r'2z/(a+z)}',r'2z/(a+z)\end{gathered}}')
    return r'\eqpart{'+ref+'}{%\n'+expr+'%\n}{'+(tags[0] if tags else '')+'}'


def handle(key,src):
    body=[]
    i=sec=minor=nt=ne=0
    while i<len(src):
        line=src[i].strip()
        i+=1
        if not line or line.startswith('> [中文附录索引]'):continue
        if line=='$$':
            a=i
            while src[i].strip()!='$$':i+=1
            body.append(equation(src[a:i],key,ne))
            ne+=1
            i+=1
        elif line.startswith('~~~'):
            body.append(r'\par\addvspace{3pt}\begingroup\setlength{\parskip}{0pt}\smallfont')
            while src[i].strip()!='~~~':
                row=src[i]
                spaces=len(row)-len(row.lstrip())
                body.append(r'\blockline{\hspace*{'+str(spaces*.45)+'em}'+mono(row.strip())+'}')
                i+=1
            body.append(r'\endgroup\par\addvspace{3pt}')
            i+=1
        elif line.startswith('|'):
            a=i-1
            while i<len(src) and src[i].startswith('|'):i+=1
            body.append(chart(src[a:i],key,nt))
            nt+=1
        elif line.startswith('##'):
            lvl,txt=line.split(' ',1)
            if lvl=='##':
                sec+=1
                name=f'{key}.s{sec:02d}'
                cmd='sect'
            else:
                assert lvl=='###'
                minor+=1
                name=f'{key}.m{minor:03d}'
                cmd='minor'
            body.append(r'\par\Needspace{5\baselineskip}'+bookmark(len(lvl),name,txt)+
                        '\\'+cmd+'{'+inline(txt,key)+'}')
        elif line.startswith('> '):
            body.append(r'\caveat{'+inline(line[2:],key)+'}')
        elif line.startswith('---'):
            body.append(r'\hairline')
        else:
            while re.sub(r'\x60[^\x60]*\x60','',line).count('$')%2:
                assert i<len(src) and src[i].strip() and src[i].strip()!='$$',(key,i,line[:60])
                line+=' '+src[i].strip()
                i+=1
            if line.startswith(('- ','* ')):
                body.append(r'\hangindent=1.45em\hangafter=1\noindent\makebox[1.45em][l]{\color{sea}\rule[.35ex]{.5em}{.5pt}}'+inline(line[2:],key)+r'\par')
            else:
                body.append(inline(line,key)+r'\par')
    return '\n'.join(body)


def article(file):
    key,title,lines=docs[file]
    order=list(docs)
    i=order.index(file)
    prev=docs[order[i-1]][0] if i else 'home'
    after=docs[order[i+1]][0] if i+1<len(order) else 'files'
    short=title if len(title)<26 else title[:24]+'…'
    spacing=''
    if key in COMPACT:
        spacing=(r'\linespread{%.3f}\basefont\setlength{\parskip}{%.2fpt plus .6pt minus .5pt}'
                 %COMPACT[key])
    out=[r'\clearpage',NAV%(key+r'\quad '+esc(short),key,'cat'+key[0]),previous%(prev,after),
         r'\point{'+key+'}',bookmark(1,key,key+' '+title),
         r'\begingroup'+spacing,
         r'\kicker{'+key+r'\qquad '+PART_TITLES[PARTS.index(key[0])]+'}',
         r'\titlefont{'+esc(title)+'}',r'{\smallfont\color{mute}\texttt{'+esc(file)+r'}\par}\addvspace{4pt}',
         handle(key,lines),r'\par\endgroup']
    return '\n'.join(out)


def file_index():
    out=[]
    paths=sorted(file_id,key=str.casefold)
    pages=(len(paths)+29)//30
    for i in range(pages):
        out+=[r'\clearpage\thispagestyle{catalogue}',NAV%('文件索引','files','home')]
        if i==0:out+=[r'\point{files}',bookmark(0,'files','文件索引')]
        start,end=i*30,(i+1)*30
        span=paths[start:end]
        out.extend([r'\kicker{程序、数据与核验记录\qquad '+str(i+1)+' / '+str(pages)+'}',
            r'\titlefont{文件索引}',r'{\indexfont\color{mute}路径相对于 \texttt{verify}。'
            r'点击篇号返回首次引用该文件的位置所在篇目。\par}\hairline',
            r'\begingroup\smallfont\renewcommand{\arraystretch}{1.16}',
            r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llr@{}}\toprule',
            r'\textsf{文件名} & \textsf{首次引用} & \textsf{引用篇数} \\ \midrule'])
        for path in span:
            target=file_id[path]
            first=linked[path][0]
            out.append(r'\hypertarget{'+target+r'}{}\texttt{'+esc(path)+r'} & \hyperlink{'+first+'}{'+first+
                       '} & '+str(len(linked[path]))+r' \\')
        out.append(r'\bottomrule\end{tabular*}\par\endgroup')
    return '\n'.join(out)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path)
    cli.add_argument('--report',action='store_true',help='also save the intermediate equation and table register')
    opts=cli.parse_args()
    out=opts.out.resolve()
    assert __debug__ and not out.is_relative_to(ROOT)
    out.mkdir(parents=True,exist_ok=True)
    load_index()
    assert docs['C94_PROOF_ZH.md'][0]=='A06'
    content=[(HERE/'notes-header.tex').read_text(encoding='utf8'),intro()]
    for part in PARTS:
        content.append(contents(part))
        for name in parts[part]:content.append(article(name))
    content.extend([file_index(),r'\label{lastpage}\end{document}',''])
    stats={'notes':len(docs),'displays':len(eqs),'tables':len(tables),'bookmarks':len(bookmarks),
           'index_entries':len(file_id),'typesetting_notes':len(messages)}
    assert (len(eqs),len(tables))==(3165,116),stats
    if opts.report:
        obj={'files':{k:docs[k][:2] for k in docs},'stats':stats,'eqs':eqs,'tables':tables,
             'messages':messages,'outline':bookmarks,'file_ids':file_id}
        (out/'layout-register.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf8')
    (out/'mathematical-notes-zh.tex').write_text('\n'.join(content),encoding='utf8',newline='\n')
    print('Built the technical reference.',stats)


if __name__=='__main__':
    main()
