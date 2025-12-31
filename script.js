/* THEME */
function toggleTheme(){
  const root=document.documentElement;
  root.dataset.theme=root.dataset.theme==="dark"?"light":"dark";
  localStorage.setItem("theme",root.dataset.theme);
}
document.documentElement.dataset.theme=
  localStorage.getItem("theme")||"light";

/* NAV */
function openSec(id){
 document.querySelectorAll("section").forEach(s=>s.classList.add("hidden"));
 document.getElementById(id).classList.remove("hidden");
}

/* INPUT VALIDATION */
function parseNumber(v){
 if(/^-?\d+(\.\d+)?\/-?\d+(\.\d+)?$/.test(v)){
  let [a,b]=v.split("/").map(Number);
  return b===0?NaN:a/b;
 }
 if(/^-?\d+(\.\d+)?$/.test(v)) return Number(v);
 return NaN;
}
function allowOnlyNumbers(inp){
 inp.dataset.tip="Numbers only (or a/b)";
 inp.addEventListener("input",()=>{
  inp.value=inp.value.replace(/[^0-9.\-\/]/g,"");
  let n=parseNumber(inp.value);
  inp.classList.toggle("invalid",isNaN(n));
 });
}

/* MATRIX HELPERS */
function build(r,c,root){
 root.innerHTML="";
 let M=[];
 for(let i=0;i<r;i++){
  M[i]=[];
  for(let j=0;j<c;j++){
   let x=document.createElement("input");
   x.value="0"; allowOnlyNumbers(x);
   root.appendChild(x); M[i][j]=x;
  }
  root.appendChild(document.createElement("br"));
 }
 return M;
}
function read(M){return M.map(r=>r.map(x=>parseNumber(x.value)||0))}
function copy(A){return A.map(r=>r.slice())}

/* OPERATIONS */
let OA=[],OB=[];
function createOp(){
 OA=build(+ra.value,+ca.value,opA);
 OB=build(+rb.value,+cb.value,opB);
}
function add(){
 let A=read(OA),B=read(OB);
 if(A.length!==B.length||A[0].length!==B[0].length){
  opRes.textContent="Addition not possible (order mismatch)";
  return;
 }
 opRes.textContent=A.map((r,i)=>r.map((v,j)=>v+B[i][j]).join(" ")).join("\n");
}
function sub(){
 let A=read(OA),B=read(OB);
 if(A.length!==B.length||A[0].length!==B[0].length){
  opRes.textContent="Subtraction not possible";
  return;
 }
 opRes.textContent=A.map((r,i)=>r.map((v,j)=>v-B[i][j]).join(" ")).join("\n");
}
function mul(){
 let A=read(OA),B=read(OB);
 if(A[0].length!==B.length){
  opRes.textContent="Multiplication not possible";
  return;
 }
 let R=A.map((r,i)=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0)));
 opRes.textContent=R.map(r=>r.join(" ")).join("\n");
}

/* FORMS */
let FM=[];
function createForms(){FM=build(+fn.value,+fn.value,fMat)}
function echelon(){
 let A=copy(read(FM)),n=A.length,steps="";
 for(let i=0;i<n;i++)
  for(let j=i+1;j<n;j++){
   let f=A[j][i]/A[i][i];
   steps+=`R${j+1}=R${j+1}-${f.toFixed(2)}R${i+1}\n`;
   for(let k=i;k<n;k++)A[j][k]-=f*A[i][k];
  }
 fRes.textContent=A.map(r=>r.map(x=>x.toFixed(2)).join(" ")).join("\n");
 fSteps.textContent=steps;
}
function gauss(){
 let A=copy(read(FM)),n=A.length,steps="";
 for(let i=0;i<n;i++){
  let p=A[i][i];
  steps+=`R${i+1}=R${i+1}/${p}\n`;
  for(let j=0;j<n;j++)A[i][j]/=p;
  for(let r=0;r<n;r++)if(r!==i){
   let f=A[r][i];
   steps+=`R${r+1}=R${r+1}-${f.toFixed(2)}R${i+1}\n`;
   for(let c=0;c<n;c++)A[r][c]-=f*A[i][c];
  }
 }
 fRes.textContent=A.map(r=>r.map(x=>x.toFixed(2)).join(" ")).join("\n");
 fSteps.textContent=steps;
}
function rank(){
 fRes.textContent="Rank = "+read(FM).filter(r=>r.some(x=>Math.abs(x)>1e-6)).length;
 fSteps.textContent="";
}

/* EQUATIONS */
let EQ=[];
function createEq(){EQ=build(+eqn.value,+eqn.value+1,eqMat)}
function solveEq(){
 let A=copy(read(EQ)),n=A.length;
 for(let i=0;i<n;i++){
  let p=A[i][i];
  for(let j=0;j<=n;j++)A[i][j]/=p;
  for(let r=0;r<n;r++)if(r!==i){
   let f=A[r][i];
   for(let c=0;c<=n;c++)A[r][c]-=f*A[i][c];
  }
 }
 eqRes.textContent=A.map((r,i)=>`x${i+1}=${r[n].toFixed(3)}`).join("\n");
}

/* EIGEN */
let EM=[];
function createEigen(){EM=build(+esize.value,+esize.value,eMat)}
function eigen(){
 let A=read(EM);
 if(A.length===2){
  let [[a,b],[c,d]]=A;
  let T=a+d,D=a*d-b*c;
  eRes.innerHTML=`λ=( ${T} ± √(${T*T-4*D}) )/2`;
  cRes.textContent=`A²-(${T})A+(${D})I=0`;
 }else{
  let [[a,b,c],[d,e,f],[g,h,i]]=A;
  let T=a+e+i;
  let S=a*e+a*i+e*i-b*d-c*g-f*h;
  let D=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
  let p=S-T*T/3;
  let q=2*T*T*T/27-T*S/3+D;
  eRes.innerHTML=
`λ=∛(-${q}/2+√((${q}/2)²+(${p}/3)³))
 +∛(-${q}/2-√((${q}/2)²+(${p}/3)³))
 +${T}/3`;
  cRes.textContent=`A³-(${T})A²+(${S})A-(${D})I=0`;
 }
}
