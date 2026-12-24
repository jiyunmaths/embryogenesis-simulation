import fs from 'node:fs/promises';
import path from 'node:path';
import {pathToFileURL} from 'node:url';
import {Presentation, PresentationFile} from '@oai/artifact-tool';

const BASE='/home/sji/Documents/Programming/Python/embryogenesis-simulation';
const WORK=BASE+'/output/presentations/2026-10-06';
const BUILD=WORK+'/.build';
const SKILL='/home/sji/.codex/plugins/cache/openai-primary-runtime/presentations/26.909.12148/skills/presentations';
const {resolvePresentationFont,applyPresentationChartFont,finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const FONT=resolvePresentationFont({fontFamily:'DejaVu Sans'});
const data=JSON.parse(await fs.readFile(BUILD+'/data.json','utf8'));
const P=Presentation.create({slideSize:{width:1280,height:720}});
const C={ink:'#172D3C',muted:'#536978',teal:'#007F86',orange:'#C45D24',blue:'#3258A2',purple:'#7B4A98',light:'#E9F0F3',grid:'#DDE6EB',white:'#FFFFFF'};
const nativeTables=[],nativeCharts=[];
const metadata=[];

function text(s,content,x,y,w,h,size=26,color=C.ink,bold=false,align='left'){
  const box=s.shapes.add({geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});
  box.text=content;
  box.text.style={typeface:FONT,fontSize:size,color,bold,alignment:align,verticalAlignment:'top',wrap:true,autoFit:'none',insets:{top:0,right:0,bottom:0,left:0}};
  return box;
}
function slide(title,subtitle='',notes=''){
  const s=P.slides.add();s.background.fill=C.white;
  const n=P.slides.items.length;
  text(s,title,64,42,1152,104,44,C.ink,true);
  if(subtitle) text(s,subtitle,64,145,1152,54,24,C.muted);
  text(s,'Embryogenesis simulation',64,674,620,22,16,C.muted);
  text(s,String(n).padStart(2,'0'),1160,672,56,24,17,C.muted,false,'right');
  s.speakerNotes.textFrame.setText(notes);
  metadata.push({slide:n,title});return s;
}
function paragraph(s,heading,body,y,x=64,w=1152){
  text(s,heading,x,y,w,40,30,C.teal,true);
  text(s,body,x,y+47,w,90,27,C.ink);
}
function table(s,values,widths,{top=214,height=344,font=25}={}){
  const t=s.tables.add({rows:values.length,columns:values[0].length,left:64,top,width:1152,height,columnWidths:widths,values});
  t.borders.assign({style:'solid',fill:C.grid,width:1});
  t.cells.block({row:0,column:0,rowCount:values.length,columnCount:values[0].length}).assign({textStyle:{typeface:FONT,fontSize:font,color:C.ink},margins:{top:14,bottom:12,left:16,right:16},anchor:'center'});
  for(let r=0;r<values.length;r++){
    t.rows[r].height=r===0?66:(height-66)/(values.length-1);
    for(let c=0;c<values[0].length;c++){
      const cell=t.getCell(r,c);cell.fill=r===0?C.ink:(r%2===0?'#F3F7F9':C.white);
      cell.text.style={typeface:FONT,fontSize:font,color:r===0?C.white:C.ink,bold:r===0};
    }
  }
  nativeTables.push(P.slides.items.length);return t;
}
function curve(s,title,series,{x=64,y=204,w=1152,h=394,min=0,max=1.8,step=.3,ytitle='SD of log activator',xtitle='Elapsed model time',xmin=0,xmax=240,xstep=60,legend=true,format='0.0'}={}){
  const chart=s.charts.add('scatter',{
    position:{left:x,top:y,width:w,height:h},title,titlePlacement:'aboveChart',titleTextStyle:{typeface:FONT,fontSize:27,fill:C.ink,bold:false},
    series:series.map(v=>({name:v.name,xValues:v.x.map(n=>Number(n.toPrecision(12))),values:v.values.map(n=>Number(n.toPrecision(12))),line:{fill:v.color,width:v.width??3,style:v.style??'solid'},marker:{symbol:'none'},valuesFormatCode:'0.000000',xValuesFormatCode:'0.0'})),
    scatterOptions:{style:'line'},hasLegend:legend,legend:{position:'bottom',overlay:false,textStyle:{typeface:FONT,fontSize:21,fill:C.ink}},
    xAxis:{visible:true,tickLabelPosition:'low',title:{text:xtitle,textStyle:{typeface:FONT,fontSize:22,fill:C.ink}},min:xmin,max:xmax,majorUnit:xstep,numberFormatCode:'0',textStyle:{typeface:FONT,fontSize:20,fill:C.muted},line:{fill:C.grid,width:1},majorGridlines:null},
    yAxis:{visible:true,title:{text:ytitle,textStyle:{typeface:FONT,fontSize:22,fill:C.ink}},min,max,majorUnit:step,numberFormatCode:format,textStyle:{typeface:FONT,fontSize:20,fill:C.muted},line:{fill:C.grid,width:1},majorGridlines:{fill:C.grid,width:1}},
    chartFill:C.white,plotAreaFill:C.white,chartLine:{fill:'none',width:0},plotAreaLine:{fill:'none',width:0}
  });applyPresentationChartFont(chart,{fontFamily:FONT});nativeCharts.push(P.slides.items.length);return chart;
}
function series(d,name,color,key='sd',style){return {name,color,x:d.time,values:d[key],style};}
function threshold(d){return {name:'Formation threshold',color:'#8C9BA5',x:d.time,values:d.time.map(()=>.1),style:'dashed',width:2};}
function notes(source,body){return body+'\n\nSources: '+source+'\nEvidence snapshot: '+data.snapshot+'. Quantitative plots sample saved observations every 3 model units and round chart coordinates to 12 significant digits for spreadsheet compatibility. Statistics use the unrounded data. Study-level inference uses developmental histories, not the nested paths as independent replicas.';}
const controlsSource='docs/polarity_conductance_controls_assessment.md; outputs/polarity-conductance-controls/protocol.json and summary.json; outputs/polarity-conductance-controls-review/2026-10-05T170941Z/assessment.json. Source hashes and plotted data are preserved in the private presentation data snapshot.';
const maintenanceSource='outputs/phase-carry-maintenance/protocol.json; original completed history/result files and pairs/*/full-refinement.json; endpoint/assay/result.json. Ten completed paths at the stated snapshot. Read-only review outputs/phase-carry-maintenance-review/2026-10-06T010106Z/assessment.json and closeout-status.json.';

// 1. Cover art is explicitly conceptual and never presented as scientific data.
{
  const s=P.slides.add();s.background.fill='#071B2D';
  s.images.add({blob:new Uint8Array(await fs.readFile(BUILD+'/assets/cover.png')),contentType:'image/png',fit:'cover',position:{left:0,top:0,width:1280,height:720},alt:'Conceptual illustration of a generic cell aggregate. AI-generated artwork, not simulation output.'});
  text(s,'Chemical order\nin embryogenesis',64,192,685,172,54,C.white,true);
  text(s,'Activator–inhibitor feedback\nin changing 3D geometry',68,406,580,106,32,'#BDDDE5');
  text(s,'Research presentation\nEvidence snapshot: 5 October 2026',68,566,650,72,22,'#BCD0DC');
  text(s,'Conceptual illustration',950,675,260,24,16,'#BFD3DE',false,'right');
  s.speakerNotes.textFrame.setText('This generic computational study asks how chemical feedback interacts with a developing cell aggregate. The cover uses AI-generated conceptual artwork. All quantitative results and the developmental cell surfaces inside the talk come from the project. The evidence snapshot is '+data.snapshot+'. No organism-specific calibration or proof of biological cell identity is claimed.');
  metadata.push({slide:1,title:'Chemical organization during embryogenesis'});
}
// 2.
{
  const s=slide('Formation and persistence need different conditions','The main finding concerns chemical organization in a changing cell aggregate.',notes(controlsSource+' '+maintenanceSource,'Conductance-preserving controls restore initiation at both polarity contrasts in three existing histories. The matched evolving controls show polarity-specific suppression in history 9 only. Developed patterns survive in all ten completed maintenance paths. Two full histories are complete at both contrasts and timesteps. History 8 is complete only at zero contrast at this snapshot.'));
  paragraph(s,'A pattern needs an opportunity to form','Evolving chemical conductances can remove the growing spatial modes before a small chemical difference becomes a pattern.',214);
  paragraph(s,'A developed pattern can persist','Completed moving runs retain strong differences even after uniform chemistry becomes linearly stable on the instantaneous contact graph.',392);
  text(s,'Scope: three existing developmental histories. Maintenance remains interim at 10/12 paths.',64,596,1152,57,24,C.muted);
}
// 3.
{
  const s=slide('The question is how order emerges from one cell','We separate the project’s three objectives so each has its own evidence.',notes('README.md; docs/results_ledger.md; manuscript/sections.md','The goal is mechanistic sufficiency of a generic model, rather than proving a universal origin of life or reproducing one species. A loss of chemical permutation symmetry differs from whole-aggregate geometric symmetry breaking.'));
  table(s,[['Objective','What we measure','Current position'],['Cell differentiation','Persistent chemical states\nand responses','Chemical states emerge\nBiological identity remains open'],['Signaling symmetry breaking','Contrast and growing modes\non the contact graph','Strongest qualified result'],['Shape symmetry breaking','Persistent anisotropy\nwith mechanical controls','Changing 3D shape\nChemical control of shape open']],[315,392,445],{height:326,font:24});
  text(s,'No fixed A/B labels assign cell identities in the current attribute model.',64,595,1152,54,26,C.teal,true);
}
// 4.
{
  const s=slide('Biology motivates the coupling','Theory and experiments support parts of the model, while its combination remains a hypothesis.',
    'Gierer A, Meinhardt H (1972). A theory of biological pattern formation. Kybernetik 12, 30–39. https://doi.org/10.1007/BF00289234\nSekine R, Shibata T, Ebisuya M (2018). Synthetic mammalian pattern formation driven by differential diffusivity of Nodal and Lefty. Nature Communications 9, 5456. https://doi.org/10.1038/s41467-018-07847-x\nMaître JL et al. (2016). Asymmetric division of contractile domains couples cell positioning and fate specification. Nature 536, 344–348. https://doi.org/10.1038/nature18958\nThese primary studies motivate asking whether chemical amplification can start, whether mechanics changes communication during that opportunity, and whether a developed state survives the resulting context. Nodal/Lefty and mouse contractility provide component-level evidence. They do not validate our exact Gierer–Meinhardt, phase-field and polarity constitutive combination.');
  paragraph(s,'Chemical amplification has experimental support','Engineered mammalian Nodal–Lefty networks produce patterns through local activation and longer-range inhibition. [1]',211);
  paragraph(s,'Mechanical differences can influence cell position','Mouse embryo experiments connect apical domains, contractility and inner–outer positioning to fate specification. [2, 3]',392);
  text(s,'Our test: can changing mechanical contacts control when a generic chemical pattern forms and persists?',64,580,1152,77,29,C.teal,true);
}
// 5.
{
  const s=slide('Cell state, polarity and identity have distinct meanings','A state is what a cell has now. Identity requires a reproducible developmental behavior.',notes('README.md definitions; manuscript/sections.md definitions; docs/attribute_development.md','Chemical state is the continuous vector (a_i,b_i). A differentiated chemical state is a persistent difference, not a threshold-assigned lineage label. Polarity is a vector pointing toward a preferential exposed/apical surface, with magnitude for strength. Identity remains a proposed operational phenotype combining chemical and mechanical attributes with persistence, response and inheritance tests. The current simulator has no autonomous fate-memory switch.'));
  table(s,[['Term','Operational meaning'],['Chemical state','Activator aᵢ and inhibitor bᵢ, continuous and well mixed within each cell'],['Polarity pᵢ','An apical direction with a strength between 0 and 1'],['Chemical differentiation','Persistent across-cell differences in state or response'],['Cell identity','A reproducible attribute/behavior class, tested for persistence, context dependence and inheritance']],[294,858],{height:390,font:25});
}
// 6.
{
  const s=slide('Local activation and inhibition amplify differences','Gierer–Meinhardt chemistry operates inside each cell and exchanges chemicals between cells.',notes('README.md; embryo/attribute_development.py and embryo/signaling.py; Gierer & Meinhardt (1972), https://doi.org/10.1007/BF00289234','Reaction terms are R_a=a²/b−a and R_b=β(a²−b). The activator increases its own production and promotes inhibitor production. The inhibitor reduces activator production. The positive uniform equilibrium is a=b=1. Transport uses Δ_V and measured volumes. Negative concentration-dilution terms correspond to conservative mechanical amount conversion. β controls inhibitor reaction speed. The current controls use β=2, D_a=0.02 and D_b=0.55, ratio 27.5, rather than the general default D_b=0.4. All quantities are nondimensional and have no one-to-one mapped gene.'));
  text(s,'daᵢ/dt = aᵢ²/bᵢ − aᵢ + Dₐ(Δᵥa)ᵢ − aᵢ d ln Vᵢ/dt',64,226,1152,58,34,C.ink,true);
  text(s,'dbᵢ/dt = β(aᵢ² − bᵢ) + Dᵦ(Δᵥb)ᵢ − bᵢ d ln Vᵢ/dt',64,320,1152,58,34,C.ink,true);
  text(s,'a²/b: self-amplification limited by the inhibitor\nβ(a² − b): inhibitor production and turnover\nΔᵥ: exchange on the current cell contact network\nd ln V/dt: dilution or concentration as cells change volume',64,422,1152,178,27,C.muted);
  text(s,'Tested setting: β = 2, Dₐ = 0.02, Dᵦ = 0.55. Faster inhibitor transport supports spatial competition.',64,601,1152,64,24,C.teal);
}
// 7.
{
  const s=slide('Transport conserves chemical amount','Contacts define exchange capacity. Cell volumes convert amount flux into concentration change.',notes('embryo/transport.py; README.md; docs/geometric_transport.md; docs/polarity_conductance_controls_assessment.md','G is symmetric and nonnegative, K=diag(G1)−G, M=diag(V). Δ_V=−M⁻¹K. The exchange equation d(V_i c_i)/dt=V_i R_c+D_cΣ_jg_ij(c_j−c_i) makes the cancellation of pair fluxes explicit. Ahat_ij=6√2 W_ij/ε for planar-interface calibration, W_ij=∫φ_i(1−φ_i)φ_j(1−φ_j)dx, and ℓ_ij is centroid separation. Numerical diffusion with true finite-volume faces has second-order benchmark behavior. Phase-field overlap is an approximate geometric closure and has not passed all curved, gapped or skew-interface tests. The old random-walk chemical operator has refinement-dependent diffusivity and is no longer the live chemical transport method. Polarity orientation averaging remains a distinct constitutive rule.'));
  text(s,'gᵢⱼ = Âᵢⱼ / ℓᵢⱼ      K = diag(G1) − G      M = diag(Vᵢ)',64,226,1152,62,34,C.ink,true);
  text(s,'Δᵥ = −M⁻¹K',64,327,1152,62,44,C.teal,true);
  text(s,'d(Vᵢcᵢ)/dt = VᵢR꜀ + D꜀ Σⱼ gᵢⱼ(cⱼ − cᵢ)',64,424,1152,65,35,C.ink,true);
  text(s,'Âᵢⱼ estimates shared interface area. ℓᵢⱼ measures cell-center separation.\nEqual and opposite contact fluxes conserve total amount during transport.',64,536,1152,100,27,C.muted);
}
// 8.
{
  const s=slide('3D cell surfaces deform through mechanical relaxation','Phase fields describe diffuse boundaries. The aggregate shape evolves rather than following a prescribed outline.',notes('README.md baseline energy; docs/model.md; embryo/attribute_development.py','Each phase field φ_i is approximately one inside cell i and zero outside. V_i=∫h(φ_i)dV with h=φ²(3−2φ). The smooth interpolation avoids endpoint sensitivity. q=φ²(1−φ)² penalizes mixed interior/exterior values. The gradient term regularizes the transition into a finite-width boundary. Baseline energy sums surface energy, preferred-volume penalties, overlap repulsion and interface adhesion. Mechanical updates use local phase-field relaxation. Because coefficients, target volumes, division and chemistry are active, the full coupled process is not simply passive minimization of a fixed global energy. No measured embryo force calibration is claimed.'));
  table(s,[['Energy contribution','Why it is present'],['Surface energy','Maintains a smooth boundary and favors compact cells'],['Volume penalty','Keeps each cell near its target size'],['Overlap repulsion','Discourages cell interpenetration'],['Contact adhesion','Favors contact between diffuse cell surfaces']],[368,784],{height:335,font:25});
  text(s,'h(φ) = φ²(3 − 2φ) measures occupied volume\nq(φ) = φ²(1 − φ)² favors interior and exterior states',64,585,1152,78,28,C.teal);
}
// 9.
{
  const s=slide('Polarity makes surface tension directional','A cell’s exposed surface provides an apical cue. The vector can then change how its cortex contracts.',notes('README.md polarity equations; embryo/attribute_development.py; docs/polarity_conductance_controls.md','r_i=tanh(a_i−1), γ_i^0=γ0(1+cγ r_i), and A_ij=A0(1+cA r_i r_j). χ modulates γ_i(x)=γ_i^0[1−χ p_i·rhat_i(x)]. Tested cγ=0.25, cA=0.35, χ=0 or 0.35. Positive χ softens the apical side and stiffens the opposite side. The p dynamics integrate the free-cortex cue, graph orientation averaging and nonlinear damping, with chemistry modulating cue gain through 2a/(1+a). Setting χ=0 removes directional tension action but retains polarity dynamics and activity-dependent tension/adhesion. Thus this is not a total polarity deletion or removal of all mechanical feedback. The apical vector is local to a cell, not a global embryo axis.'));
  text(s,'γᵢ(x) = γᵢ⁰ [1 − χ pᵢ · r̂ᵢ(x)]',64,238,1152,72,43,C.ink,true);
  paragraph(s,'The vector gives direction and strength','pᵢ points toward the exposed apical side. Its magnitude measures polarity strength. r̂ᵢ points outward from the cell center.',357);
  paragraph(s,'The parameter χ controls mechanical action','χ = 0.35 produces directional tension. χ = 0 removes this action while retaining polarity dynamics and chemical modulation of tension/adhesion.',510);
}
// 10.
{
  const s=slide('Development changes chemistry and 3D cell shape','Illustrative developmental pilot, history 7, using the original numerical method.',notes('output/figures/emergent-chemical-states.png; output/figures/emergent-chemical-states-provenance.json; manuscript/visualize_emergent_states.py','Only the original figure’s 3D developmental panel is shown. It contains true phase-field surfaces from one paired developmental history. The top branch keeps material coefficients constant and the bottom includes full coupling with polarity. Hue is activator concentration, not a cell-fate label. This original-method zygote result is illustrative and remains pending full carry developmental and spatial qualification. It should not be counted as three carry histories or as proof of biological identity. Cropping changes presentation framing only.'));
  s.images.add({blob:new Uint8Array(await fs.readFile(BUILD+'/assets/development-surfaces.png')),contentType:'image/png',fit:'contain',position:{left:64,top:196,width:1152,height:392},alt:'Measured 3D phase-field surfaces during one original-method paired zygote history, constant material mechanics and full coupling. Color represents activator activity. Faithful crop of panel A.'});
  text(s,'Surfaces show cell shape. Color shows chemical state.\nCurrent qualified evidence below tests mature continuations, not fresh zygote development.',64,597,1152,70,24,C.muted);
}
// 11.
{
  const s=slide('The controls ask what permits formation','Matched mature 16-cell states start at model time 150 and evolve for another 240 units.',notes(controlsSource+' '+maintenanceSource,'The formation factorial crosses χ=0/0.35 and evolving/fixed conductances from near-uniform chemistry in histories 7,8,9, at Δt=0.00375 and 0.001875. Fixed transport keeps G(0) while M(t), geometry, polarity, concentration dilution and mechanical feedback continue to evolve. The new maintenance test starts with developed chemical states on corresponding mature geometries and retains evolving transport. Histories are existing developmental histories inherited from old-method preparation. Neither reused paths nor timesteps provide additional independent histories. Carry mechanics preserves small float32 phase-field updates in a float64 residual. GPU uses resident PyTorch arrays/matrix work and custom CUDA mechanics, geometry and polarity.'));
  table(s,[['Comparison','What changes','What remains active'],['Initiation','Nearly uniform start\nχ = 0 versus 0.35','Mechanics and live conductances'],['Conductance intervention','G(t) versus G(0)','Moving cells, current volumes,\npolarity and dilution'],['Maintenance','Developed chemical start\nχ = 0 versus 0.35','Mechanics and live conductances']],[274,392,486],{height:335,font:24});
  text(s,'Three existing histories. Two timesteps. GPU paths are nested numerical measurements.',64,586,1152,67,26,C.teal,true);
}
// 12.
{
  const s=slide('Polarity-specific suppression occurs in one history','The evolving-contact comparison retains the original 1/3 reporting rule.',notes(controlsSource,'Fine-timestep final S values are rounded for display. Formation requires S>0.1 throughout elapsed 216–240, not just at the last observation. History 9 forms at χ=0 and fails at χ=0.35. Histories 7 and 8 fail at both contrasts, demonstrating a shared moving-context restriction that cannot be attributed specifically to χ from these comparisons. Both timesteps agree on these outcomes. This fraction describes the three tested histories, not a population estimate.'));
  table(s,[['History','Evolving contacts, χ = 0','Evolving contacts, χ = 0.35'],['7','No formation\nFinal S = 1.88 × 10⁻⁶','No formation\nFinal S = 8.06 × 10⁻⁹'],['8','No formation\nFinal S = 8.10 × 10⁻⁷','No formation\nFinal S = 8.67 × 10⁻⁹'],['9','Formation\nFinal S = 1.5832','No formation\nFinal S = 1.36 × 10⁻⁸']],[170,491,491],{height:338,font:25});
  text(s,'S = across-cell SD(ln a). Sustained formation requires S > 0.1 over the final 24 units.',64,589,1152,60,25,C.muted);
}
// 13.
{
  const s=slide('Preserving conductances restores formation','All three histories form at χ = 0.35 when the initial chemical exchange capacities remain available.',notes(controlsSource,'The plot shows fine-timestep χ=0.35 fixed-conductance paths for histories 7,8,9 and history 9 evolving contacts for comparison. Each fixed path satisfies the final 216–240 window. The χ=0 fixed controls also form, with onset differences less than 0.02 model units from the χ=0.35 fixed branch. G(0) is held fixed but M(t) is current. No geometry freeze, removal of dilution or frozen reservoir is implied. Rescue supports a conductance-mediated contribution. It does not establish unique mediation or a general physical fixed-network closure.'));
  const a=data.controls['7:0.35:fixed-conductances'],b=data.controls['8:0.35:fixed-conductances'],c=data.controls['9:0.35:fixed-conductances'],d=data.controls['9:0.35:baseline'];
  curve(s,'Chemical contrast with preserved exchange capacities',[series(a,'Fixed G, history 7',C.teal),series(b,'Fixed G, history 8',C.blue),series(c,'Fixed G, history 9',C.purple),series(d,'Evolving G, history 9',C.orange),threshold(a)],{h:393});
  text(s,'Cells still move. Volumes and dilution remain live. Chemical G stays fixed.',64,613,1152,49,25,C.teal,true);
}
// 14.
{
  const s=slide('A changing graph can close the growth opportunity','Directional tension makes the uniform-state growth rate become negative earlier in history 9.',notes(controlsSource,'Snapshot spectra use eigenvalues of M^(-1/2)KM^(-1/2), with growth from J−λ diag(D_a,D_b), J=[[1,−1],[2β,−β]]. For β=2, D_a=0.02, D_b=0.55, the continuous unstable band is 4.3250286248<λ<42.0386077388. Only finite graph modes count. Evolving history 9 crosses zero at 136.96753153 with χ=0 and 46.20620713 with χ=0.35. Fixed branches retain two unstable spatial modes at each saved observation. Snapshot growth is about uniform chemistry on the chemical operator and is not a full stability calculation of the evolving coupled system.'));
  const a=data.controls['9:0:baseline'],b=data.controls['9:0.35:baseline'],c=data.controls['9:0.35:fixed-conductances'];
  curve(s,'Largest instantaneous spatial growth rate, history 9',[series(a,'Evolving G, χ = 0',C.teal,'growth'),series(b,'Evolving G, χ = 0.35',C.orange,'growth'),series(c,'Fixed G, χ = 0.35',C.purple,'growth'),{name:'Zero growth',x:a.time,values:a.time.map(()=>0),color:'#8C9BA5',style:'dashed',width:2}],{min:-.3,max:.15,step:.15,ytitle:'Growth rate',format:'0.00',h:393});
  text(s,'The fixed-network branch retains growing modes. These are frozen snapshots of a moving system.',64,613,1152,51,25,C.muted);
}
// 15.
{
  const s=slide('Developed patterns survive moving mechanics','Matched χ = 0.35 continuations retain contrast in histories 7 and 9 at both tested timesteps.',notes(maintenanceSource,'These fine-level developed-start curves run from t=150 to390 with live conservative conductances, dilution, polarity and chemistry–mechanics coupling. All ten completed paths retain S>0.1 at every saved observation, including all five completed full coarse/fine pairs. Histories 7/9 are complete at both contrasts. History 8 χ=0 is complete; χ=0.35 is pending at the snapshot, so do not claim fully completed 3/3 maintenance or 12/12 paths. Sampled no-loss does not prove indefinite persistence or absence of unsampled short fluctuations.'));
  const a=data.maintenance['7:0.35'],b=data.maintenance['9:0.35'];
  curve(s,'Developed-start chemical contrast',[series(a,'History 7, χ = 0.35',C.teal),series(b,'History 9, χ = 0.35',C.purple),threshold(a)],{h:390});
  text(s,'Interim: 10/12 paths complete, 5/6 full pairs pass. History 8 at χ = 0.35 remains pending.',64,610,1152,58,25,C.muted);
}
// 16.
{
  const s=slide('The starting chemical state changes the outcome','History 9 at the same positive polarity contrast illustrates initiation versus maintenance.',notes(controlsSource+' '+maintenanceSource,'Both curves have the same mature starting mechanical context and χ=0.35, ratio27.5, mature duration240 and fine dt. Chemical initial conditions differ: near-uniform versus the developed reference state. Chemistry couples to mechanics, so subsequent geometries can diverge and this comparison alone is not bistability on one fixed geometry. The endpoint assay on a single frozen operator separately tests local uniform/patterned coexistence. Fine final S developed=1.5645418753451565 and near-uniform=1.3631665465767617e−8.'));
  const a=data.maintenance['9:0.35'],b=data.controls['9:0.35:baseline'];
  curve(s,'History 9, χ = 0.35, live contacts',[series(a,'Developed chemical start',C.teal),series(b,'Near-uniform chemical start',C.orange),threshold(a)],{h:390});
  text(s,'Final S = 1.5645 from the developed start. The near-uniform start stays near zero.',64,610,1152,56,26,C.teal,true);
}
// 17.
{
  const s=slide('Frozen endpoints support local coexistence','On the same endpoint operator, small perturbations can return to either uniform or patterned chemistry.',notes(maintenanceSource,'Example: history9 fine χ=0.35 developed-start endpoint. Frozen uniform Jacobian maximum real eigenvalue −0.2414823283. Pattern-control Jacobian maximum real eigenvalue −0.5884343950. DOP853 and Radau independently agree. Pattern control and two small patterned perturbations settle to a pattern with S≈1.5654464. Two near-uniform starts settle near(1,1). All ten completed endpoint assays support local coexistence at this snapshot. Finite sampled basin tests and chemical-only Jacobians on frozen geometry do not prove global bistability or stability of the full moving mechanochemical system.'));
  const e=data.maintenance_endpoints['seed-9_fine_chi-0.35_pattern'];
  table(s,[['Endpoint preparation','Settled chemical state','Largest Jacobian growth'],['Developed state + small perturbations','Patterned\nS ≈ 1.5654',e.trials[0].jacobian_max_real.toFixed(3)],['Near-uniform + small perturbations','Uniform\nS ≈ 0',e.spectrum.uniform_jacobian_max_real.toFixed(3)]],[418,424,310],{height:285,font:25});
  text(s,'Example: history 9, χ = 0.35. Both local growth rates are negative.',64,540,1152,42,28,C.teal,true);
  text(s,'This chemical-only endpoint test separates a finite-amplitude pattern from uniform-state instability.',64,594,1152,60,25,C.muted);
}
// 18.
{
  const s=slide('Numerical qualification protects the interpretation','Small phase-field updates must accumulate rather than disappear in float32 rounding.',notes('docs/phase_carry_polarity_assessment.md; outputs/phase-carry-convergence; outputs/phase-carry-maintenance/implementation-verification.json; '+maintenanceSource,'Carry retains a float64 residual beneath visible float32 phase fields. It corrects update rounding rather than changing the target physical equations. The prior no-carry history9 formation refinement discrepancy was0.03750 and failed the unchanged0.01 criterion. Carry adjacent timestep errors were0.000410 and0.000205 with ratio1.998. The completed conductance controls have all12 full pairs passing with max0.000409631. All five completed new maintenance full pairs pass, maximum log concentration error1.444285939e−5 versus0.01. All numerical gates and physical checks remain as prespecified. First-order overall splitting, endpoint-independent DOP853/Radau checks and mature GPU validation do not substitute for full zygote spatial convergence or geometric conductance closure.'));
  table(s,[['Check','Evidence at this snapshot'],['Phase-field accumulation','Float64 residual carries small updates beneath float32 fields'],['Raw timestep agreement','5/5 completed maintenance pairs pass\nMax log-concentration error = 1.44 × 10⁻⁵, gate = 0.01'],['Physical and endpoint checks','Volumes, boundary clearance and amount accounting pass\n10/10 completed endpoint assays pass'],['Scope still open','Fresh zygote development and full spatial convergence\nGeneral geometric conductance accuracy']],[354,798],{height:386,font:24});
}
// 19.
{
  const s=slide('Identity tests ask whether behavior follows context','Earlier exchange and challenge assays suggest the network supports distinct cell behaviors.',notes('docs/results_ledger.md; manuscript/sections.md; earlier exchange, neighbor-context and isolation assessments','This slide reports qualitative observations from original-method moving paths or frozen assays with states inherited from those paths. They are pending carry revalidation and should not be pooled as qualified current carry identity claims. Exchanges showed reorganization and donor-nearer responses in the tested histories. Neighbor challenges changed responses. Isolation removed differences, whereas communicating contexts could support distinct states. These observations motivate network-supported context sensitivity, not autonomous fate identity. Repeated challenges are nested within histories. Do not carry old response amplitudes, onset times or the262-fold moving/frozen ratio forward without re-derivation.'));
  table(s,[['Assay','Original-method observation','What it asks'],['State exchange','Chemical responses reorganize\nafter changing context','Does behavior follow the cell\nor its surroundings?'],['Neighbor challenge','Changing nearby states alters\nresponses','Does communication help\nmaintain differences?'],['Isolation','Differences decay without\nthe original network','Are states autonomous\nor collectively supported?']],[263,451,438],{height:344,font:24});
  text(s,'Evidence label: original method or inherited state. Carry revalidation remains required.',64,597,1152,53,25,C.orange,true);
}
// 20.
{
  const s=slide('The model explains a conditional route to organization','It connects contact remodeling to the opportunity for chemical differentiation.',notes(controlsSource+' '+maintenanceSource+' README.md assumptions and docs/results_ledger.md','The strongest qualified evidence concerns mature chemical initiation and maintenance. A general phase diagram, multiple independent developmental origins, fresh carry zygote development, oxygen/nutrient limitation, biological calibration and true inherited identity remain open. The study assumes sufficient nutrients and oxygen; cell growth/division do not depend on resource variables. Current accepted data do not demonstrate activator-inhibitor-caused global shape symmetry breaking, cavity formation or an identified mouse lineage mechanism.'));
  paragraph(s,'Supported within the tested model','Preserving communication capacity rescues formation. Developed chemical differences can persist after the graph no longer destabilizes uniform chemistry.',212);
  paragraph(s,'Still missing from the biological explanation','Inherited cell identity, a validated path from fresh zygote development, and chemically caused large-scale shape symmetry breaking remain unproven.',387);
  text(s,'Assumption: nutrients and oxygen are sufficient. The model has no resource-limited growth or metabolism.',64,581,1152,74,25,C.muted);
}
// 21.
{
  const s=slide('The next tests sharpen the identity question','Priority follows the strength and limits of the current evidence.',notes('docs/plan.md; docs/phase_carry_maintenance.md; docs/results_ledger.md','First finish and review the history8 positive-contrast maintenance pair, keeping original gates. Then carry-revalidate state exchange and neighbor challenges on qualified developed states, prespecifying response similarity and amplitudes. Separate donor state from recipient communication context with matched starts, chemical/mass accounting and moving mechanics. Longer term test inheritance through division on a qualified development backend, spatial transport accuracy and robustness across genuinely independent histories. A wet-lab-inspired prediction is that preserving or restoring communication during a formation window could allow initiation, whereas an established state could be less sensitive to the same later mechanical intervention. This is a model prediction, not reported wet-lab confirmation.'));
  paragraph(s,'Close the current maintenance experiment','Complete history 8 at χ = 0.35 and review its timestep and endpoint checks.',213);
  paragraph(s,'Revalidate the behavior tests with carry','Exchange chemical states between contexts, then challenge neighbors on qualified moving geometries.',369);
  paragraph(s,'Test inheritance and developmental formation','Follow daughter states through division and qualify the full trajectory from a fresh zygote.',525);
}
// 22.
{
  const s=slide('Communication history matters for cell differences','The most useful result is a distinction between starting order and sustaining it.',notes(controlsSource+' '+maintenanceSource,'Concluding interpretation: polarity-dependent mechanical remodeling can restrict the chemical growth opportunity, with a conductance intervention supporting one causal contribution. Existing finite-amplitude chemical organization can remain after the instantaneous uniform growth opportunity closes. This conclusion is conditional on the tested parameters, three existing histories, mature prepared states and current numerical qualification. Cellular identity and whole-embryo shape causality remain future questions.'));
  text(s,'A changing cell network can close\nthe opportunity to form a pattern.',64,234,1152,122,43,C.ink,true);
  text(s,'An established pattern can survive\nafter that opportunity has closed.',64,402,1152,122,43,C.teal,true);
  text(s,'A testable model of chemical differentiation and its mechanical context.',64,588,1152,52,28,C.muted);
}
// 23. Full energy for technical discussion.
{
  const s=slide('Appendix: the baseline mechanical energy','Each term has a distinct physical role. Active coefficients change during development.',notes('README.md energy equations; docs/model.md; embryo/attribute_development.py','Exact baseline: E=Σ_i∫γ_i(x)[ε²/2|∇φ_i|²+q(φ_i)]dx +Σ_i K_V/(2V_i^target)(V_i−V_i^target)² +(R/2)Σ_(i<j)∫φ_i²φ_j²dx −Σ_(i<j)A_ij∫q(φ_i)q(φ_j)dx. During a mechanical update activity, polarity, target volumes and centroid fields are held as coefficients. The force includes ε²∇·(γ_i∇φ_i)−γ_i q′(φ_i) plus the volume/overlap/adhesion terms, retaining spatial γ gradients. ε sets diffuse interface scale, K_V volume stiffness, R overlap strength, A_ij contact attraction, γ_i interface tension and V_i^target growth/division target. Active feedback means the whole trajectory is not a fixed-energy gradient flow.'));
  text(s,'E = Σᵢ ∫ γᵢ(x) [ε²|∇φᵢ|²/2 + q(φᵢ)] dx',64,219,1152,53,34,C.ink,true);
  text(s,'     + Σᵢ Kᵥ (Vᵢ − Vᵢᵗᵃʳᵍᵉᵗ)² / (2Vᵢᵗᵃʳᵍᵉᵗ)',64,297,1152,53,34,C.ink,true);
  text(s,'     + (R/2) Σᵢ<ⱼ ∫ φᵢ²φⱼ² dx',64,375,1152,53,34,C.ink,true);
  text(s,'     − Σᵢ<ⱼ Aᵢⱼ ∫ q(φᵢ)q(φⱼ) dx',64,453,1152,53,34,C.ink,true);
  text(s,'ε: boundary width     Kᵥ: volume stiffness     R: overlap repulsion\nγᵢ: surface tension     Aᵢⱼ: contact adhesion     Vᵢᵗᵃʳᵍᵉᵗ: preferred cell volume',64,564,1152,91,26,C.muted);
}
// 24.
{
  const s=slide('Appendix: instability is a finite-graph question','A continuum instability band only matters when the contact graph has modes inside it.',notes(controlsSource+' Nakao H, Mikhailov AS (2010). Turing patterns in network-organized activator-inhibitor systems. Nature Physics6,544–550. https://doi.org/10.1038/nphys1651; https://arxiv.org/abs/1005.1986','Use the volume-symmetrized graph to compute λ, since Δ_V itself is generally asymmetric under the Euclidean inner product. Uniform kinetics are stable for β2. Modal growth is the largest real eigenvalue of J−λD, with λ≥0. For β2 and ratio27.5 the unstable band is(4.3250,42.0386). Increasing cell count or mechanically changing contact capacities can move discrete modes across this band. The nonautonomous time dependence requires additional analysis beyond snapshot eigenvalues. This slide gives the diagnostic, not a proof of full moving-system stability.'));
  text(s,'M⁻¹ᐟ² K M⁻¹ᐟ² u = λu',64,238,1152,65,40,C.ink,true);
  text(s,'J = [ 1   −1 ]       modal growth from J − λ diag(Dₐ, Dᵦ)\n      [ 2β  −β ]',64,337,1152,92,31,C.ink,true);
  text(s,'At the tested parameters:  4.3250 < λ < 42.0386',64,472,1152,63,35,C.teal,true);
  text(s,'If every discrete spatial mode lies outside this band, small differences decay.\nA developed finite-amplitude state can still occupy a different stable basin.',64,570,1152,87,26,C.muted);
}
// Computational and developmental implementation.
{
  const s=slide('Appendix: development and computing','The mature GPU backend and the developmental CPU model have separate validation scopes.',notes('README.md; docs/cytokinesis.md; docs/model.md#resident-gpu-backend-validation; embryo/model.py; embryo/attribute_development.py','Development begins with one phase-field cell on CPU. Division normals follow the longest resolved cell axis, with appropriate safeguards for nearly degenerate axes. Progressive equatorial constriction precedes mechanically gated abscission. Occupancy and chemical amount partitioning account for daughter volumes. The cleavage sequence has no growth between divisions and does not depend on nutrient limitation. The mature GPU backend keeps PyTorch arrays and chemical matrix operations resident and uses custom CUDA for mechanics and spatial geometry/polarity. Field products may be float32; chemistry, transport, force and geometry accumulation use float64. Carry stores a float64 phase residual. The chemistry integrator is SSPRK2 with positive substeps on a frozen graph. Overall mechanics–chemistry splitting remains first order. GPU development/division is not scientifically qualified.'));
  table(s,[['Component','Implementation and scope'],['Developmental cleavage','Longest-axis orientation and progressive constriction\nConservative daughter occupancy and chemical amounts'],['Mature moving runs','Resident PyTorch arrays and chemical matrix operations\nCustom CUDA mechanics, geometry and polarity'],['Time integration','SSPRK2 chemical substeps on each frozen graph\nFirst-order mechanics–chemistry splitting']],[319,833],{height:345,font:24});
  text(s,'GPU qualification covers mature nondividing cells. Fresh zygote development needs its own tests.',64,597,1152,65,25,C.muted);
}
// Primary references.
{
  const s=slide('Selected references','Primary papers motivate the model and its biological questions.',
    '[1] Sekine R, Shibata T, Ebisuya M (2018). Synthetic mammalian pattern formation driven by differential diffusivity of Nodal and Lefty. Nature Communications9,5456. https://doi.org/10.1038/s41467-018-07847-x\n[2] Maître JL et al. (2016). Asymmetric division of contractile domains couples cell positioning and fate specification. Nature536,344–348. https://doi.org/10.1038/nature18958\n[3] Korotkevich E et al. (2017). The Apical Domain Is Required and Sufficient for the First Lineage Segregation in the Mouse Embryo. Developmental Cell40,235–247.e7. https://doi.org/10.1016/j.devcel.2017.01.006\nTuring AM (1952). The chemical basis of morphogenesis. https://doi.org/10.1098/rstb.1952.0012\nGierer A, Meinhardt H (1972). A theory of biological pattern formation. https://doi.org/10.1007/BF00289234\nNakao H, Mikhailov AS (2010). Turing patterns in network-organized activator-inhibitor systems. https://doi.org/10.1038/nphys1651');
  const lines=[
    '[1] Sekine et al. (2018). Synthetic Nodal–Lefty pattern formation.\nNature Communications. doi:10.1038/s41467-018-07847-x',
    '[2] Maître et al. (2016). Contractile domains, positioning and fate.\nNature. doi:10.1038/nature18958',
    '[3] Korotkevich et al. (2017). Apical domain and first lineage segregation.\nDevelopmental Cell. doi:10.1016/j.devcel.2017.01.006',
    'Gierer & Meinhardt (1972). A theory of biological pattern formation.\nKybernetik. doi:10.1007/BF00289234',
    'Nakao & Mikhailov (2010). Turing patterns on networks.\nNature Physics. doi:10.1038/nphys1651'
  ];
  lines.forEach((v,i)=>text(s,v,64,211+i*86,1152,76,24,i<3?C.ink:C.muted));
}
// Reproducibility / protocol reference for the audience.
{
  const s=slide('Study evidence and reproducibility','Protocol-backed local results accompany the code and manuscript.',notes('README.md; docs/results_ledger.md; docs/polarity_conductance_controls_assessment.md; docs/moving_initiation_controls_assessment.md; docs/phase_carry_maintenance.md; outputs/phase-carry-maintenance-review/2026-10-06T010106Z/assessment.json','Carry conductance protocol SHA-256 bc6b748601c96c357c47d12a6a77912fd0613b4b7eb3f448505bb7d8e1899934. Maintenance protocol SHA-2563a293494c46c6fbe12a540c9ce2109c3c1f488494206af0fbbe0c836975db573. The presentation captures10 maintenance paths only. Current deck data verifies62 referenced original files by SHA-256, recomputes log-activator SD and every saved plotted trajectory spectrum, and preserves exact data in embedded native chart workbook snapshots. Different panels may represent numerical paths nested within one of the three developmental histories. Repository and original scientific records are unchanged by presentation generation.'));
  paragraph(s,'Methods and claims','README and results ledger define the model, evidence levels and unresolved claims.',215);
  paragraph(s,'Current completed mechanism controls','The polarity–conductance assessment reports all controls, numerical gates and frozen endpoints.',375);
  paragraph(s,'Latest maintenance evidence','This presentation freezes the 10 completed paths at 21:33 EDT, 5 October 2026. The remaining history-8 positive-contrast pair is pending.',535);
}

await fs.mkdir(BUILD+'/previews',{recursive:true});
await fs.mkdir(WORK+'/.codex-finalizer',{recursive:true});
const candidate=WORK+'/.codex-finalizer/candidate-final.pptx';
await (await PresentationFile.exportPptx(P)).save(candidate);
await fs.writeFile(BUILD+'/slides.json',JSON.stringify(metadata,null,2));
console.log('AUTHORED '+metadata.length+' slides. Native chart slides: '+nativeCharts.join(','));
const finalPath=WORK+'/deliverables/embryogenesis-study-final.pptx';
const result=await finalizePresentation({workspaceDir:WORK,candidatePath:candidate,finalPath,
 pythonExecutable:'/home/sji/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python',
 integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',
 layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',
 layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-bullet-geometry','--validate-heading-fit',...nativeTables.flatMap(n=>['--require-native-table-slide',String(n)])],
 requiredNativeTableOwnerSlides:nativeTables,requiredNativeChartOwnerSlides:nativeCharts,
 materializeLiteralChartWorkbooks:true,nativeChartTargetApplication:'portable',
 fontPolicy:{basis:'design',families:[FONT]},verifyArtifactToolImport:true,
 receiptPath:WORK+'/.codex-finalizer/validation-final.json'});
console.log(JSON.stringify({finalPath:result.finalPath,byteCount:result.byteCount,sha256:result.finalSha256,layoutWarnings:result.presentationLayout.warnings,charts:result.nativeQuantitativeCharts.report.passed,workbookPackaging:result.chartDataPackaging}));
// Author-time previews supplement the subsequent final-file render.
for(let i=0;i<P.slides.items.length;i++){
  const s=P.slides.items[i];
  const png=await P.export({slide:s,format:'png',scale:1});
  await fs.writeFile(BUILD+'/previews/slide-'+String(i+1).padStart(2,'0')+'.png',new Uint8Array(await png.arrayBuffer()));
  const layout=await s.export({format:'layout'});
  await fs.writeFile(BUILD+'/previews/slide-'+String(i+1).padStart(2,'0')+'.json',await layout.text());
}
console.log('All previews complete.');
