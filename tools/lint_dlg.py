#!/usr/bin/env python3
"""Lint a .dlg: balanced BEGIN/END, unique control names per dialog, qualified references resolve, script/program/list targets exist."""
import re,sys
bad=0
for f in sys.argv[1:]:
    s=open(f).read()
    lines=s.split('\n')
    depth=0;
    for n,l in enumerate(lines,1):
        t=l.strip()
        if t=='BEGIN': depth+=1
        elif t=='END':
            depth-=1
            if depth<0: print(f,n,'END without BEGIN');bad+=1;depth=0
    if depth: print(f,'unbalanced BEGIN/END',depth);bad+=1
    dialogs={}
    for m in re.finditer(r'^DIALOG (\w+).*?\nBEGIN\n(.*?)\nEND$',s,re.M|re.S):
        names=[]
        for l in m.group(2).split('\n'):
            mm=re.match(r'\s*(TEXT|TEXTBOX|EDIT|VARLIST|VARNAME|COMBOBOX|SPINNER|CHECKBOX|RADIO|GROUPBOX|BUTTON|FILE|LISTBOX|COLOR|BITMAP|FRAME|CHECKBOXGROUP|EXP|VARLIST)\s+(\w+)\s',l)
            if mm: names.append(mm.group(2))
        for x in set(names):
            if names.count(x)>1: print(f,m.group(1),'duplicate control',x);bad+=1
        dialogs[m.group(1)]=set(names)
    allnames=[x for v in dialogs.values() for x in v]
    for x in set(allnames):
        if allnames.count(x)>1: print(f,'name used in several dialogs (legal, flagged):',x)
    for m in re.finditer(r'\b(\w+)\.(\w+)\.(?:\w+)',s):
        d,c=m.group(1),m.group(2)
        if d in dialogs and c not in dialogs[d]: print(f,'undefined control',d+'.'+c);bad+=1
    lists=set(re.findall(r'^LIST (\w+)',s,re.M)); scripts=set(re.findall(r'^SCRIPT (\w+)',s,re.M)); progs=set(re.findall(r'^PROGRAM (\w+)',s,re.M))
    for m in re.finditer(r'(?:contents|values)\((\w+)\)',s):
        if m.group(1) not in lists: print(f,'undefined list',m.group(1));bad+=1
    for m in re.finditer(r'(?:onclickon|onclickoff|onselchange|onpush)\((?:script |program )?(\w+(?:\.\w+)*)\)',s):
        t=m.group(1)
        if '.' not in t and t not in scripts|progs: print(f,'undefined target',t);bad+=1
    for m in re.finditer(r'^\s*(?:script|program) (\w+)\s*$',s,re.M):
        if m.group(1) not in scripts|progs: print(f,'undefined script/program',m.group(1));bad+=1
    # unreferenced controls in command that do not exist (e.g. main.xyz where xyz in another dialog)
    for m in re.finditer(r'\b(main|terms|pri)\.(\w+)\b',s):
        d,c=m.groups()
        if d in dialogs and c not in dialogs[d] and not re.match(r'(enable|disable|show|hide|setvalue|seton|setoff)$',c): print(f,'undefined',d+'.'+c);bad+=1
    print(f,'dialogs:',{k:len(v) for k,v in dialogs.items()},'lists',len(lists),'scripts/programs',len(scripts|progs))
sys.exit(1 if bad else 0)
