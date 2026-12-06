/* Rubik solver v8: two-phase search with symmetry-reduced phase-1
 * coordinates. Original implementation written for this entry.
 *
 * Architecture: a C core compiled to WebAssembly, driven by main.ts.
 * All move tables, symmetry tables and pruning tables are derived at
 * startup from a 3D sticker model of the cube, so no table data is
 * shipped in the repository.
 *
 * Search outline:
 *   - Phase 1 (reach the subgroup <U,D,R2,L2,F2,B2>) is enumerated by
 *     increasing depth over the coordinates (twist, flip, slice).
 *     Lower bounds come from three pair pruning tables whose first
 *     coordinate is reduced by the 16 symmetries that preserve the
 *     UD axis, with conjugated lookup.
 *   - Every phase-1 endpoint is scored with phase-2 pruning tables
 *     (corner perm x slice perm, UD edge perm x corner combination,
 *     both symmetry-reduced) and, when it can beat the incumbent,
 *     solved optimally by iterative-deepening phase-2 search
 *     (branch and bound on the total length).
 *   - The search runs in six frames (three axes, normal and inverse)
 *     under a shared node budget; budgeting is by node count only,
 *     never by the clock, so output is deterministic.
 *   - Every candidate solution is verified by replaying its moves on
 *     the original cube before it is accepted.
 */

typedef unsigned char u8;
typedef unsigned short u16;
typedef unsigned int u32;
typedef int i32;
typedef signed char i8;
typedef long long i64;

/* ------------------------------------------------------------------ */
/* Cube geometry: 54 stickers, each a position and a normal in Z^3.    */
/* Face order U R F D L B; facelet index = face*9 + row*3 + col.       */
/* ------------------------------------------------------------------ */

static const i32 FACE_N[6][3] = {
  {0,1,0}, {1,0,0}, {0,0,1}, {0,-1,0}, {-1,0,0}, {0,0,-1}
};
/* right and up vectors of each face as drawn in the standard net */
static const i32 FACE_U[6][3] = {
  {1,0,0}, {0,0,-1}, {1,0,0}, {1,0,0}, {0,0,1}, {-1,0,0}
};
static const i32 FACE_V[6][3] = {
  {0,0,-1}, {0,1,0}, {0,1,0}, {0,0,1}, {0,1,0}, {0,1,0}
};

static i32 stickerPos[54][3];
static i32 stickerNrm[54][3];

/* corner positions, Kociemba order: URF UFL ULB UBR DFR DLF DBL DRB */
static const i32 CORNER_POS[8][3] = {
  {1,1,1},{-1,1,1},{-1,1,-1},{1,1,-1},{1,-1,1},{-1,-1,1},{-1,-1,-1},{1,-1,-1}
};
/* edge positions: UR UF UL UB DR DF DL DB FR FL BL BR */
static const i32 EDGE_POS[12][3] = {
  {1,1,0},{0,1,1},{-1,1,0},{0,1,-1},{1,-1,0},{0,-1,1},
  {-1,-1,0},{0,-1,-1},{1,0,1},{-1,0,1},{-1,0,-1},{1,0,-1}
};

/* facelets of each cubie position, filled by initGeometry */
static i32 cornerFacelet[8][3];   /* sticker indices, cyclic order */
static i32 cornerNrm[8][3][3];    /* their normals, same order */
static i32 edgeFacelet[12][2];
static i32 edgeNrm[12][2][3];

static i32 iabs(i32 x){ return x<0?-x:x; }

static void initGeometry(void){
  for(i32 f=0;f<6;f++){
    for(i32 row=0;row<3;row++){
      for(i32 col=0;col<3;col++){
        i32 fi=f*9+row*3+col;
        for(i32 a=0;a<3;a++){
          stickerPos[fi][a]=FACE_N[f][a]+(col-1)*FACE_U[f][a]+(1-row)*FACE_V[f][a];
          stickerNrm[fi][a]=FACE_N[f][a];
        }
      }
    }
  }
  /* corners: cyclic order of normals starting at the y normal, then the
   * normal reached by a clockwise step viewed from outside the corner */
  for(i32 c=0;c<8;c++){
    i32 found[3]; i32 nf=0;
    for(i32 fi=0;fi<54;fi++){
      if(stickerPos[fi][0]==CORNER_POS[c][0]&&stickerPos[fi][1]==CORNER_POS[c][1]&&stickerPos[fi][2]==CORNER_POS[c][2])
        found[nf++]=fi;
    }
    i32 yIdx=-1;
    for(i32 k=0;k<3;k++) if(stickerNrm[found[k]][1]!=0) yIdx=k;
    i32 order[3]; order[0]=found[yIdx];
    i32 rest[2]; i32 nr=0;
    for(i32 k=0;k<3;k++) if(k!=yIdx) rest[nr++]=found[k];
    /* cross(yN, n) . p < 0 marks the clockwise-next normal */
    i32 cr[3];
    cr[0]=stickerNrm[order[0]][1]*stickerNrm[rest[0]][2]-stickerNrm[order[0]][2]*stickerNrm[rest[0]][1];
    cr[1]=stickerNrm[order[0]][2]*stickerNrm[rest[0]][0]-stickerNrm[order[0]][0]*stickerNrm[rest[0]][2];
    cr[2]=stickerNrm[order[0]][0]*stickerNrm[rest[0]][1]-stickerNrm[order[0]][1]*stickerNrm[rest[0]][0];
    i32 dot=cr[0]*CORNER_POS[c][0]+cr[1]*CORNER_POS[c][1]+cr[2]*CORNER_POS[c][2];
    if(dot<0){ order[1]=rest[0]; order[2]=rest[1]; }
    else     { order[1]=rest[1]; order[2]=rest[0]; }
    for(i32 k=0;k<3;k++){
      cornerFacelet[c][k]=order[k];
      for(i32 a=0;a<3;a++) cornerNrm[c][k][a]=stickerNrm[order[k]][a];
    }
  }
  for(i32 e=0;e<12;e++){
    i32 nf=0;
    for(i32 fi=0;fi<54;fi++){
      if(stickerPos[fi][0]==EDGE_POS[e][0]&&stickerPos[fi][1]==EDGE_POS[e][1]&&stickerPos[fi][2]==EDGE_POS[e][2]){
        edgeFacelet[e][nf]=fi;
        for(i32 a=0;a<3;a++) edgeNrm[e][nf][a]=stickerNrm[fi][a];
        nf++;
      }
    }
  }
}

/* face (0..5) whose outward normal equals n */
static i32 faceOfNormal(const i32 n[3]){
  for(i32 f=0;f<6;f++)
    if(FACE_N[f][0]==n[0]&&FACE_N[f][1]==n[1]&&FACE_N[f][2]==n[2]) return f;
  return -1;
}

/* ------------------------------------------------------------------ */
/* Cubie state                                                         */
/* ------------------------------------------------------------------ */

typedef struct { u8 cp[8]; u8 co[8]; u8 ep[12]; u8 eo[12]; } Cube;

static void cubeSolved(Cube *c){
  for(i32 i=0;i<8;i++){ c->cp[i]=(u8)i; c->co[i]=0; }
  for(i32 i=0;i<12;i++){ c->ep[i]=(u8)i; c->eo[i]=0; }
}

/* primary (reference) sticker color of a cubie, as a face index */
static i32 cornerPrimaryColor(i32 cubie){
  /* the sticker whose home normal is along the y axis */
  for(i32 k=0;k<3;k++) if(cornerNrm[cubie][k][1]!=0) return faceOfNormal(cornerNrm[cubie][k]);
  return -1;
}
static i32 edgePrimaryColor(i32 cubie){
  i32 axis = (EDGE_POS[cubie][1]!=0)?1:2; /* UD edges: y, slice edges: z */
  for(i32 k=0;k<2;k++) if(edgeNrm[cubie][k][axis]!=0) return faceOfNormal(edgeNrm[cubie][k]);
  return -1;
}

/* parse 54 face colors (face indices 0..5) into a cubie state.
 * Returns 0 on success. */
static i32 parseCube(const u8 col[54], Cube *c){
  for(i32 p=0;p<8;p++){
    i32 cols[3];
    for(i32 k=0;k<3;k++) cols[k]=col[cornerFacelet[p][k]];
    i32 cubie=-1;
    for(i32 j=0;j<8;j++){
      i32 home[3];
      for(i32 k=0;k<3;k++) home[k]=faceOfNormal(cornerNrm[j][k]);
      i32 match=1;
      for(i32 k=0;k<3;k++){
        i32 seen=0;
        for(i32 m=0;m<3;m++) if(home[m]==cols[k]) seen=1;
        if(!seen) match=0;
      }
      if(match){ cubie=j; break; }
    }
    if(cubie<0) return -1;
    c->cp[p]=(u8)cubie;
    i32 prim=cornerPrimaryColor(cubie);
    i32 ori=-1;
    for(i32 k=0;k<3;k++) if(cols[k]==prim) ori=k;
    if(ori<0) return -1;
    c->co[p]=(u8)ori;
  }
  for(i32 p=0;p<12;p++){
    i32 cols[2];
    for(i32 k=0;k<2;k++) cols[k]=col[edgeFacelet[p][k]];
    i32 cubie=-1;
    for(i32 j=0;j<12;j++){
      i32 h0=faceOfNormal(edgeNrm[j][0]), h1=faceOfNormal(edgeNrm[j][1]);
      if((h0==cols[0]&&h1==cols[1])||(h0==cols[1]&&h1==cols[0])){ cubie=j; break; }
    }
    if(cubie<0) return -1;
    c->ep[p]=(u8)cubie;
    i32 prim=edgePrimaryColor(cubie);
    i32 pAxis=(EDGE_POS[p][1]!=0)?1:2;
    i32 ori=1;
    for(i32 k=0;k<2;k++)
      if(cols[k]==prim && edgeNrm[p][k][pAxis]!=0) ori=0;
    c->eo[p]=(u8)ori;
  }
  return 0;
}

/* inverse: build face colors from a cubie state */
static void buildColors(const Cube *c, u8 col[54]){
  for(i32 f=0;f<6;f++) col[f*9+4]=(u8)f;
  for(i32 p=0;p<8;p++){
    i32 j=c->cp[p]; i32 o=c->co[p];
    for(i32 k=0;k<3;k++){
      /* cubie sticker with home normal cornerNrm[j][k] sits at cyclic
       * slot (k+o)%3 of position p */
      i32 slot=(k+o)%3;
      col[cornerFacelet[p][slot]]=(u8)faceOfNormal(cornerNrm[j][k]);
    }
  }
  for(i32 p=0;p<12;p++){
    i32 j=c->ep[p];
    i32 pAxis=(EDGE_POS[p][1]!=0)?1:2;
    i32 prim=edgePrimaryColor(j);
    for(i32 k=0;k<2;k++){
      i32 homeCol=faceOfNormal(edgeNrm[j][k]);
      i32 slot;
      if(homeCol==prim){
        slot = (edgeNrm[p][0][pAxis]!=0)?0:1;
        if(c->eo[p]) slot=1-slot;
      }else{
        slot = (edgeNrm[p][0][pAxis]!=0)?1:0;
        if(c->eo[p]) slot=1-slot;
      }
      col[edgeFacelet[p][slot]]=(u8)homeCol;
    }
  }
}

static i32 cubeIsSolved(const Cube *c){
  for(i32 i=0;i<8;i++) if(c->cp[i]!=i||c->co[i]!=0) return 0;
  for(i32 i=0;i<12;i++) if(c->ep[i]!=i||c->eo[i]!=0) return 0;
  return 1;
}

/* ------------------------------------------------------------------ */
/* Moves: index = face*3 + power (0 quarter CW, 1 half, 2 quarter CCW)*/
/* ------------------------------------------------------------------ */

static const i32 FACE_AXIS[6]={0,1,2,0,1,2}; /* U R F D L B -> y x z y x z */

static void rotVec(i32 v[3], i32 axis, i32 dir){
  /* rotate by dir*90 degrees about the given axis (0=x,1=y,2=z),
   * right-hand rule for dir=+1 */
  i32 x=v[0],y=v[1],z=v[2];
  if(axis==0){ if(dir>0){ v[1]=-z; v[2]=y; } else { v[1]=z; v[2]=-y; } }
  else if(axis==1){ if(dir>0){ v[0]=z; v[2]=-x; } else { v[0]=-z; v[2]=x; } }
  else { if(dir>0){ v[0]=-y; v[1]=x; } else { v[0]=y; v[1]=-x; } }
}

/* move tables: position i receives the cubie from src[i], orientation
 * increases by delta[i] */
static u8 moveCpSrc[18][8], moveCoDelta[18][8];
static u8 moveEpSrc[18][12], moveEoDelta[18][12];

static void applyMoveCube(const Cube *in, i32 m, Cube *out){
  for(i32 i=0;i<8;i++){
    out->cp[i]=in->cp[moveCpSrc[m][i]];
    out->co[i]=(u8)((in->co[moveCpSrc[m][i]]+moveCoDelta[m][i])%3);
  }
  for(i32 i=0;i<12;i++){
    out->ep[i]=in->ep[moveEpSrc[m][i]];
    out->eo[i]=(u8)(in->eo[moveEpSrc[m][i]]^moveEoDelta[m][i]);
  }
}

static void initMoves(void){
  /* sticker-level: rotate the layer of each face turn on a solved cube
   * and read the cubie tables back */
  u8 solvedCol[54];
  for(i32 f=0;f<6;f++) for(i32 k=0;k<9;k++) solvedCol[f*9+k]=(u8)f;
  for(i32 face=0;face<6;face++){
    i32 axis = (FACE_N[face][0]!=0)?0:((FACE_N[face][1]!=0)?1:2);
    i32 sign = FACE_N[face][axis];
    for(i32 power=0;power<3;power++){
      i32 pos[54][3], nrm[54][3];
      for(i32 fi=0;fi<54;fi++){
        for(i32 a=0;a<3;a++){ pos[fi][a]=stickerPos[fi][a]; nrm[fi][a]=stickerNrm[fi][a]; }
      }
      i32 turns = (power==0)?1:((power==1)?2:3);
      /* clockwise viewed from outside = -90 deg about the outward normal */
      for(i32 t=0;t<turns;t++){
        for(i32 fi=0;fi<54;fi++){
          if(pos[fi][axis]==sign){
            rotVec(pos[fi],axis,-sign);
            rotVec(nrm[fi],axis,-sign);
          }
        }
      }
      u8 col[54];
      for(i32 fi=0;fi<54;fi++){
        /* sticker fi moved to (pos,nrm); find the facelet with that
         * position and normal and paint it with fi's solved color */
        for(i32 gj=0;gj<54;gj++){
          if(stickerPos[gj][0]==pos[fi][0]&&stickerPos[gj][1]==pos[fi][1]&&stickerPos[gj][2]==pos[fi][2]&&
             stickerNrm[gj][0]==nrm[fi][0]&&stickerNrm[gj][1]==nrm[fi][1]&&stickerNrm[gj][2]==nrm[fi][2]){
            col[gj]=solvedCol[fi];
            break;
          }
        }
      }
      Cube c;
      parseCube(col,&c);
      i32 m=face*3+power;
      for(i32 i=0;i<8;i++){ moveCpSrc[m][i]=c.cp[i]; moveCoDelta[m][i]=c.co[i]; }
      for(i32 i=0;i<12;i++){ moveEpSrc[m][i]=c.ep[i]; moveEoDelta[m][i]=c.eo[i]; }
    }
  }
}

/* ------------------------------------------------------------------ */
/* Coordinates                                                         */
/* ------------------------------------------------------------------ */

static i32 binom[13][13];
static void initBinom(void){
  for(i32 n=0;n<13;n++){ binom[n][0]=binom[n][n]=1; for(i32 k=1;k<n;k++) binom[n][k]=binom[n-1][k-1]+binom[n-1][k]; }
}
static i32 Cnk(i32 n,i32 k){ if(k<0||k>n||n<0) return 0; return binom[n][k]; }

#define NTWIST 2187
#define NFLIP 2048
#define NSLICE 495
#define NCPERM 40320
#define NEPERM 40320
#define NSPERM 24
#define NCCOMB 70
#define SLICE_GOAL 494

static i32 twistOf(const Cube *c){
  i32 t=0; for(i32 i=6;i>=0;i--) t=t*3+c->co[i]; return t;
}
static void twistToCo(i32 t, u8 co[8]){
  i32 s=0; for(i32 i=0;i<7;i++){ co[i]=(u8)(t%3); s+=co[i]; t/=3; }
  co[7]=(u8)((3-(s%3))%3);
}
static i32 flipOf(const Cube *c){
  i32 f=0; for(i32 i=10;i>=0;i--) f=(f<<1)|c->eo[i]; return f;
}
static void flipToEo(i32 f, u8 eo[12]){
  i32 s=0; for(i32 i=0;i<11;i++){ eo[i]=(u8)(f&1); s+=eo[i]; f>>=1; }
  eo[11]=(u8)(s&1);
}
static i32 sliceOf(const Cube *c){
  i32 r=0,k=0;
  for(i32 p=0;p<12;p++) if(c->ep[p]>=8){ r+=Cnk(p,k+1); k++; }
  return r;
}
static void sliceToEp(i32 s, u8 ep[12]){
  i32 pos[4]; i32 rem=s;
  for(i32 k=3;k>=0;k--){
    i32 p=k;
    while(Cnk(p+1,k+1)<=rem) p++;
    pos[k]=p; rem-=Cnk(p,k+1);
  }
  i32 isSlice[12]={0};
  for(i32 k=0;k<4;k++) isSlice[pos[k]]=1;
  i32 si=8, ui=0;
  for(i32 p=0;p<12;p++) ep[p]=(u8)(isSlice[p]?si++:ui++);
}
static i32 permRank(const u8 *p, i32 n){
  i32 r=0;
  for(i32 i=0;i<n;i++){
    i32 cnt=0;
    for(i32 j=i+1;j<n;j++) if(p[j]<p[i]) cnt++;
    i32 fact=1; for(i32 k=2;k<=n-1-i;k++) fact*=k;
    r+=cnt*fact;
  }
  return r;
}
static void permUnrank(i32 r, i32 n, u8 *p){
  u8 avail[12]; for(i32 i=0;i<n;i++) avail[i]=(u8)i;
  for(i32 i=0;i<n;i++){
    i32 fact=1; for(i32 k=2;k<=n-1-i;k++) fact*=k;
    i32 idx=r/fact; r%=fact;
    p[i]=avail[idx];
    for(i32 j=idx;j<n-1;j++) avail[j]=avail[j+1];
  }
}
static i32 cpermOf(const Cube *c){ return permRank(c->cp,8); }
static i32 epermOf(const Cube *c){ return permRank(c->ep,8); }
static i32 spermOf(const Cube *c){
  u8 p[4]; for(i32 i=0;i<4;i++) p[i]=(u8)(c->ep[8+i]-8);
  return permRank(p,4);
}
static i32 ccombOf(const Cube *c){
  i32 r=0,k=0;
  for(i32 p=0;p<8;p++) if(c->cp[p]<4){ r+=Cnk(p,k+1); k++; }
  return r;
}

/* coordinate move tables */
static u16 twistMove[NTWIST][18];
static u16 flipMove[NFLIP][18];
static u16 sliceMove[NSLICE][18];
static u16 cpermMove[NCPERM][18];
static u16 epermMove[NEPERM][18];
static u8 spermMove[NSPERM][18];
static u8 ccombMove[NCCOMB][18];

static void initCoordMoves(void){
  Cube c,out;
  for(i32 t=0;t<NTWIST;t++){
    cubeSolved(&c); twistToCo(t,c.co);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); twistMove[t][m]=(u16)twistOf(&out); }
  }
  for(i32 f=0;f<NFLIP;f++){
    cubeSolved(&c); flipToEo(f,c.eo);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); flipMove[f][m]=(u16)flipOf(&out); }
  }
  for(i32 s=0;s<NSLICE;s++){
    cubeSolved(&c); sliceToEp(s,c.ep);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); sliceMove[s][m]=(u16)sliceOf(&out); }
  }
  for(i32 r=0;r<NCPERM;r++){
    cubeSolved(&c); permUnrank(r,8,c.cp);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); cpermMove[r][m]=(u16)cpermOf(&out); }
  }
  for(i32 r=0;r<NEPERM;r++){
    cubeSolved(&c); permUnrank(r,8,c.ep);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); epermMove[r][m]=(u16)epermOf(&out); }
  }
  for(i32 r=0;r<NSPERM;r++){
    cubeSolved(&c); u8 p[4]; permUnrank(r,4,p);
    for(i32 i=0;i<4;i++) c.ep[8+i]=(u8)(p[i]+8);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); spermMove[r][m]=(u8)spermOf(&out); }
  }
  for(i32 r=0;r<NCCOMB;r++){
    cubeSolved(&c);
    /* unrank combination of UD-corner positions */
    i32 pos[4]; i32 rem=r;
    for(i32 k=3;k>=0;k--){ i32 p=k; while(Cnk(p+1,k+1)<=rem) p++; pos[k]=p; rem-=Cnk(p,k+1); }
    i32 isUD[8]={0}; for(i32 k=0;k<4;k++) isUD[pos[k]]=1;
    i32 ui=0,di=4;
    for(i32 p=0;p<8;p++) c.cp[p]=(u8)(isUD[p]?ui++:di++);
    for(i32 m=0;m<18;m++){ applyMoveCube(&c,m,&out); ccombMove[r][m]=(u8)ccombOf(&out); }
  }
}

/* ------------------------------------------------------------------ */
/* Symmetries preserving the UD axis (16): dihedral action on the xz   */
/* plane times an optional y flip. Each symmetry is stored as a       */
/* cubie transform (source positions + orientation deltas, with a     */
/* sign for corner orientation under reflections).                     */
/* ------------------------------------------------------------------ */

/* Symmetry action is relabeling (conjugation): positions and cubie
 * identities are both mapped by T, so cp' = T . cp . T^-1, corner
 * orientation is negated under reflections, edge orientation is
 * preserved. This is the action under which two-phase distances are
 * invariant. */
#define NSYM 16
static u8 symCIdx[NSYM][8];   /* corner position image under T */
static u8 symEIdx[NSYM][12];  /* edge position image under T */
static i32 symDet[NSYM];
static i32 symMat[NSYM][3][3];
static u8 symStickerDst[NSYM][54]; /* sticker fi moves to index symStickerDst */
static u8 symColorMap[NSYM][6];    /* color c renamed to symColorMap[c] */

/* symmetry action by sticker-level conjugation: permute stickers by T
 * and rename colors by T, then parse back. Guaranteed to conjugate
 * moves to moves (cubie-level shortcuts get edge orientation wrong
 * when T swaps the x/z axes). */
static void applySymCube(const Cube *in, i32 s, Cube *out){
  u8 col[54], col2[54];
  buildColors(in,col);
  for(i32 fi=0;fi<54;fi++) col2[symStickerDst[s][fi]]=symColorMap[s][col[fi]];
  parseCube(col2,out);
}

static void initSymmetries(void){
  /* transforms: (x,z) -> dihedral images, y -> ysign*y.
   * dihedral element d in 0..7: rotation by (d%4)*90 deg about y,
   * optionally composed with the reflection x -> -x. */
  i32 s=0;
  for(i32 ysign=1;ysign>=-1;ysign-=2){
    for(i32 d=0;d<8;d++){
      i32 mat[3][3]={{0,0,0},{0,0,0},{0,0,0}};
      i32 rot=d%4; i32 refl=d/4;
      static const i32 COS4[4]={1,0,-1,0};
      static const i32 SIN4[4]={0,1,0,-1};
      i32 bx[2],bz[2];
      bx[0]=COS4[rot]; bx[1]=-SIN4[rot];
      bz[0]=SIN4[rot]; bz[1]=COS4[rot];
      if(refl){ bx[0]=-bx[0]; bx[1]=-bx[1]; }
      mat[0][0]=bx[0]; mat[2][0]=bx[1];
      mat[0][2]=bz[0]; mat[2][2]=bz[1];
      mat[1][1]=ysign;
      for(i32 a=0;a<3;a++) for(i32 b=0;b<3;b++) symMat[s][a][b]=mat[a][b];
      symDet[s]=(mat[0][0]*mat[2][2]-mat[0][2]*mat[2][0])*ysign;
      for(i32 c=0;c<8;c++){
        i32 p[3];
        for(i32 a=0;a<3;a++) p[a]=mat[a][0]*CORNER_POS[c][0]+mat[a][1]*CORNER_POS[c][1]+mat[a][2]*CORNER_POS[c][2];
        for(i32 j=0;j<8;j++)
          if(CORNER_POS[j][0]==p[0]&&CORNER_POS[j][1]==p[1]&&CORNER_POS[j][2]==p[2]) symCIdx[s][c]=(u8)j;
      }
      for(i32 e=0;e<12;e++){
        i32 p[3];
        for(i32 a=0;a<3;a++) p[a]=mat[a][0]*EDGE_POS[e][0]+mat[a][1]*EDGE_POS[e][1]+mat[a][2]*EDGE_POS[e][2];
        for(i32 j=0;j<12;j++)
          if(EDGE_POS[j][0]==p[0]&&EDGE_POS[j][1]==p[1]&&EDGE_POS[j][2]==p[2]) symEIdx[s][e]=(u8)j;
      }
      for(i32 fi=0;fi<54;fi++){
        i32 np[3], nn[3];
        for(i32 a=0;a<3;a++){
          np[a]=mat[a][0]*stickerPos[fi][0]+mat[a][1]*stickerPos[fi][1]+mat[a][2]*stickerPos[fi][2];
          nn[a]=mat[a][0]*stickerNrm[fi][0]+mat[a][1]*stickerNrm[fi][1]+mat[a][2]*stickerNrm[fi][2];
        }
        for(i32 fj=0;fj<54;fj++){
          if(stickerPos[fj][0]==np[0]&&stickerPos[fj][1]==np[1]&&stickerPos[fj][2]==np[2]&&
             stickerNrm[fj][0]==nn[0]&&stickerNrm[fj][1]==nn[1]&&stickerNrm[fj][2]==nn[2]){
            symStickerDst[s][fi]=(u8)fj;
            break;
          }
        }
      }
      for(i32 c=0;c<6;c++){
        i32 n[3];
        for(i32 a=0;a<3;a++) n[a]=mat[a][0]*FACE_N[c][0]+mat[a][1]*FACE_N[c][1]+mat[a][2]*FACE_N[c][2];
        symColorMap[s][c]=(u8)faceOfNormal(n);
      }
      s++;
    }
  }
}

/* symmetry action on coordinates */
static u16 symTwist[NSYM][NTWIST];
static u16 symFlip[NSYM][NFLIP];
static u16 symSlice[NSYM][NSLICE];
static u16 symCperm[NSYM][NCPERM];
static u16 symEperm[NSYM][NEPERM];
static u8 symSperm[NSYM][NSPERM];
static u8 symCcomb[NSYM][NCCOMB];

static void initSymCoords(void){
  Cube c,out;
  for(i32 s=0;s<NSYM;s++){
    i32 invC[8], invE[12];
    for(i32 i=0;i<8;i++) invC[symCIdx[s][i]]=i;
    for(i32 i=0;i<12;i++) invE[symEIdx[s][i]]=i;
    /* twist: corner orientation permutes, negated under reflection */
    for(i32 t=0;t<NTWIST;t++){
      u8 co[8]; twistToCo(t,co);
      i32 v=0, mul=1;
      for(i32 i=0;i<7;i++){
        i32 o=co[invC[i]];
        if(symDet[s]<0) o=(3-o)%3;
        v+=o*mul; mul*=3;
      }
      symTwist[s][t]=(u16)v;
    }
    /* slice: positions of slice cubies map under symEIdx */
    for(i32 x=0;x<NSLICE;x++){
      i32 pos[4]; i32 rem=x;
      for(i32 k=3;k>=0;k--){ i32 p=k; while(Cnk(p+1,k+1)<=rem) p++; pos[k]=p; rem-=Cnk(p,k+1); }
      i32 mp[4];
      for(i32 k=0;k<4;k++) mp[k]=symEIdx[s][pos[k]];
      for(i32 a=0;a<4;a++) for(i32 b=a+1;b<4;b++) if(mp[b]<mp[a]){ i32 tmp=mp[a]; mp[a]=mp[b]; mp[b]=tmp; }
      i32 v=0;
      for(i32 k=0;k<4;k++) v+=Cnk(mp[k],k+1);
      symSlice[s][x]=(u16)v;
    }
    /* permutations: conjugation cp' = T cp T^-1 */
    for(i32 r=0;r<NCPERM;r++){
      u8 cp[8], cp2[8]; permUnrank(r,8,cp);
      for(i32 i=0;i<8;i++) cp2[i]=symCIdx[s][cp[invC[i]]];
      symCperm[s][r]=(u16)permRank(cp2,8);
    }
    for(i32 r=0;r<NEPERM;r++){
      u8 ep[8], ep2[8]; permUnrank(r,8,ep);
      for(i32 i=0;i<8;i++) ep2[i]=symEIdx[s][ep[invE[i]]];
      symEperm[s][r]=(u16)permRank(ep2,8);
    }
    for(i32 r=0;r<NSPERM;r++){
      cubeSolved(&c); u8 p[4]; permUnrank(r,4,p);
      for(i32 i=0;i<4;i++) c.ep[8+i]=(u8)(p[i]+8);
      applySymCube(&c,s,&out); symSperm[s][r]=(u8)spermOf(&out);
    }
    for(i32 r=0;r<NCCOMB;r++){
      cubeSolved(&c);
      i32 pos[4]; i32 rem=r;
      for(i32 k=3;k>=0;k--){ i32 p=k; while(Cnk(p+1,k+1)<=rem) p++; pos[k]=p; rem-=Cnk(p,k+1); }
      i32 isUD[8]={0}; for(i32 k=0;k<4;k++) isUD[pos[k]]=1;
      i32 ui=0,di=4;
      for(i32 p=0;p<8;p++) c.cp[p]=(u8)(isUD[p]?ui++:di++);
      applySymCube(&c,s,&out); symCcomb[s][r]=(u8)ccombOf(&out);
    }
  }
}

/* symmetry classes for a coordinate: classOf[x], symToRep[x], and a
 * bitmask of the symmetries mapping x to its representative (the
 * stabilizer coset needed for unique pair canonicalization) */
static i32 buildClasses(i32 n, u16 *symTab /* [NSYM][n] row-major per sym */, u16 *classOf, u8 *symToRep, u16 *stabMask){
  static i32 repClass[40320];
  for(i32 i=0;i<n;i++) repClass[i]=-1;
  i32 nClass=0;
  for(i32 x=0;x<n;x++){
    i32 best=x; i32 bestS=0;
    for(i32 s=0;s<NSYM;s++){
      i32 v=symTab[s*n+x];
      if(v<best){ best=v; bestS=s; }
    }
    if(repClass[best]<0) repClass[best]=nClass++;
    classOf[x]=(u16)repClass[best];
    symToRep[x]=(u8)bestS;
    u16 mask=0;
    for(i32 s=0;s<NSYM;s++) if(symTab[s*n+x]==best) mask|=(u16)(1u<<s);
    stabMask[x]=mask;
  }
  return nClass;
}

static u16 twistClass[NTWIST]; static u8 twistSymToRep[NTWIST]; static u16 twistStab[NTWIST]; static i32 nTwistClass;
static u16 flipClass[NFLIP]; static u8 flipSymToRep[NFLIP]; static u16 flipStab[NFLIP]; static i32 nFlipClass;
static u16 cpermClass[NCPERM]; static u8 cpermSymToRep[NCPERM]; static u16 cpermStab[NCPERM]; static i32 nCpermClass;
static u16 epermClass[NEPERM]; static u8 epermSymToRep[NEPERM]; static u16 epermStab[NEPERM]; static i32 nEpermClass;

/* canonical second coordinate: min of symB[s][b] over the symmetries
 * mapping a to its representative */
static i32 canonB(const u16 *symB, i32 nB, u16 mask, i32 b){
  i32 best=nB;
  for(i32 s=0;s<NSYM;s++) if(mask&(1u<<s)){
    i32 v=symB[s*nB+b];
    if(v<best) best=v;
  }
  return best;
}

/* ------------------------------------------------------------------ */
/* Pruning tables (symmetry-reduced first coordinate, conjugated      */
/* second coordinate), built by BFS in the quotient space.            */
/* ------------------------------------------------------------------ */

/* generic BFS for pair (A,B): A reduced by symmetry, B conjugated.
 * moveA: [nA][18], moveB: [nB][18], symB: [NSYM][nB].
 * goalA, goalB: goal coordinates. moves: list of move indices. */
static void buildPairTable(
  i32 nA, const u16 *moveA, const u16 *classA, const u8 *symToRepA, const u16 *stabA, i32 nClassA,
  i32 nB, const u16 *moveB, const u16 *symB,
  i32 goalA, i32 goalB, const i32 *moves, i32 nMoves,
  u8 *table /* [nClassA][nB] */, i32 *queue /* scratch nClassA*nB */)
{
  i32 total=nClassA*nB;
  for(i32 i=0;i<total;i++) table[i]=0xFF;
  /* representatives: for each class, the raw A with symToRep==0 achieving min */
  static i32 repOfClass[4096];
  for(i32 i=0;i<nClassA;i++) repOfClass[i]=-1;
  for(i32 a=0;a<nA;a++) if(symToRepA[a]==0) repOfClass[classA[a]]=a;
  i32 qh=0,qt=0;
  i32 start=classA[goalA]*nB+canonB(symB,nB,stabA[goalA],goalB);
  table[start]=0; queue[qt++]=start;
  while(qh<qt){
    i32 cur=queue[qh++];
    i32 cA=cur/nB, b=cur%nB;
    i32 a=repOfClass[cA];
    i32 d=table[cur];
    for(i32 mi=0;mi<nMoves;mi++){
      i32 m=moves[mi];
      i32 a2=moveA[a*18+m];
      i32 b2=moveB[b*18+m];
      i32 idx=classA[a2]*nB+canonB(symB,nB,stabA[a2],b2);
      if(table[idx]==0xFF){ table[idx]=(u8)(d+1); queue[qt++]=idx; }
    }
  }
}

static const i32 ALL_MOVES[18]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17};
static const i32 P2_MOVES[10]={0,1,2,9,10,11,4,13,7,16};

static u8 *pruneTwistSlice;   /* [nTwistClass][NSLICE] */
static u8 *pruneFlipSlice;    /* [nFlipClass][NSLICE] */
static u8 *pruneTwistFlip;    /* [nTwistClass][NFLIP] */
static u8 *pruneCpermSperm;   /* [nCpermClass][NSPERM] */
static u8 *pruneEpermCcomb;   /* [nEpermClass][NCCOMB] */
static u16 symSperm16[NSYM][NSPERM];
static u16 symCcomb16[NSYM][NCCOMB];
static void initRawTables(void);
static void buildPDB(void);

static u8 g_pool[192*1024*1024];
static i32 g_poolUsed=0;
static void *poolAlloc(i32 bytes){
  void *p=&g_pool[g_poolUsed];
  g_poolUsed+=(bytes+7)&~7;
  return p;
}
static i32 g_queue[700000];

/* The flip coordinate has no symmetry action of its own: conjugation
 * flips eo at a position depending on whether the cubie type matches
 * the position type, which is slice-coordinate information. The pair
 * (flip, slice) does have a well-defined action, used here.
 * fsFlipBit[s][sl]: bit p set iff conjugation by s flips eo at the
 * preimage position p (for any state with slice coordinate sl). */
static u16 fsFlipBit[NSYM][NSLICE];
static u8 fsInvE[NSYM][12];

static void initFlipSliceAction(void){
  for(i32 s=0;s<NSYM;s++)
    for(i32 i=0;i<12;i++) fsInvE[s][symEIdx[s][i]]=(u8)i;
  for(i32 s=0;s<NSYM;s++){
    for(i32 sl=0;sl<NSLICE;sl++){
      Cube c,out; cubeSolved(&c);
      sliceToEp(sl,c.ep);
      applySymCube(&c,s,&out);
      u16 mask=0;
      for(i32 i=0;i<12;i++) if(out.eo[i]) mask|=(u16)(1u<<fsInvE[s][i]);
      fsFlipBit[s][sl]=mask;
    }
  }
}

static void pairActionFS(i32 s,i32 flip,i32 slice,i32 *outFlip,i32 *outSlice){
  i32 eo[12]; i32 par=0;
  for(i32 i=0;i<11;i++){ eo[i]=(flip>>i)&1; par^=eo[i]; }
  eo[11]=par;
  u16 mask=fsFlipBit[s][slice];
  i32 f=0;
  for(i32 i=0;i<11;i++){
    i32 p=fsInvE[s][i];
    i32 bit=eo[p]^((mask>>p)&1);
    if(bit) f|=1<<i;
  }
  *outFlip=f;
  *outSlice=symSlice[s][slice];
}

/* fast form: flip' = fsPerm[s][flip] ^ fsXor[s][slice] */
static u16 fsPerm[NSYM][NFLIP];
static u16 fsXor[NSYM][NSLICE];

static void initFlipSliceFast(void){
  for(i32 s=0;s<NSYM;s++){
    for(i32 f=0;f<NFLIP;f++){
      i32 dummy, f2;
      pairActionFS(s,f,SLICE_GOAL,&f2,&dummy);
      /* fsFlipBit at SLICE_GOAL is 0 (types match), so f2 is the pure
       * bit permutation part */
      fsPerm[s][f]=(u16)f2;
    }
    for(i32 sl=0;sl<NSLICE;sl++){
      i32 f2, dummy;
      pairActionFS(s,0,sl,&f2,&dummy);
      fsXor[s][sl]=(u16)f2;
    }
  }
}

static i32 canonFS(i32 flip,i32 slice){ /* returns flip*NSLICE+slice of canonical pair */
  i32 best=flip*NSLICE+slice;
  for(i32 s=0;s<NSYM;s++){
    i32 key=(fsPerm[s][flip]^fsXor[s][slice])*NSLICE+symSlice[s][slice];
    if(key<best) best=key;
  }
  return best;
}

static void buildFlipSlicePair(void){
  pruneFlipSlice=(u8*)poolAlloc(NFLIP*NSLICE);
  for(i32 i=0;i<NFLIP*NSLICE;i++) pruneFlipSlice[i]=0xFF;
  i32 qh=0,qt=0;
  i32 start=canonFS(0,SLICE_GOAL);
  pruneFlipSlice[start]=0; g_queue[qt++]=start;
  while(qh<qt){
    i32 cur=g_queue[qh++];
    i32 f=cur/NSLICE, sl=cur%NSLICE;
    i32 d=pruneFlipSlice[cur];
    for(i32 m=0;m<18;m++){
      i32 idx=canonFS(flipMove[f][m],sliceMove[sl][m]);
      if(pruneFlipSlice[idx]==0xFF){ pruneFlipSlice[idx]=(u8)(d+1); g_queue[qt++]=idx; }
    }
  }
}

/* twist x flip has no well-defined pair action (flip needs slice), so
 * build the full table by plain BFS */
static void buildTwistFlipPlain(void){
  i32 total=NTWIST*NFLIP;
  pruneTwistFlip=(u8*)poolAlloc(total);
  i32 *q=(i32*)poolAlloc(total*4);
  for(i32 i=0;i<total;i++) pruneTwistFlip[i]=0xFF;
  i32 qh=0,qt=0;
  pruneTwistFlip[0]=0; q[qt++]=0;
  while(qh<qt){
    i32 cur=q[qh++];
    i32 tw=cur/NFLIP, fl=cur%NFLIP;
    i32 d=pruneTwistFlip[cur];
    for(i32 m=0;m<18;m++){
      i32 idx=twistMove[tw][m]*NFLIP+flipMove[fl][m];
      if(pruneTwistFlip[idx]==0xFF){ pruneTwistFlip[idx]=(u8)(d+1); q[qt++]=idx; }
    }
  }
}

static void initPruning(void){
  nTwistClass=buildClasses(NTWIST,&symTwist[0][0],twistClass,twistSymToRep,twistStab);
  nCpermClass=buildClasses(NCPERM,&symCperm[0][0],cpermClass,cpermSymToRep,cpermStab);
  nEpermClass=buildClasses(NEPERM,&symEperm[0][0],epermClass,epermSymToRep,epermStab);

  pruneTwistSlice=(u8*)poolAlloc(nTwistClass*NSLICE);
  buildPairTable(NTWIST,&twistMove[0][0],twistClass,twistSymToRep,twistStab,nTwistClass,
                 NSLICE,&sliceMove[0][0],&symSlice[0][0],
                 0,SLICE_GOAL,ALL_MOVES,18,pruneTwistSlice,g_queue);
  initFlipSliceAction();
  initFlipSliceFast();
  buildFlipSlicePair();
  buildTwistFlipPlain();

  /* phase-2 tables: sperm/ccomb move tables are u8; widen on the fly
   * via static u16 copies */
  static u16 spermMove16[NSPERM][18];
  static u16 ccombMove16[NCCOMB][18];
  for(i32 i=0;i<NSPERM;i++) for(i32 m=0;m<18;m++) spermMove16[i][m]=spermMove[i][m];
  for(i32 i=0;i<NCCOMB;i++) for(i32 m=0;m<18;m++) ccombMove16[i][m]=ccombMove[i][m];
  for(i32 s=0;s<NSYM;s++){
    for(i32 i=0;i<NSPERM;i++) symSperm16[s][i]=symSperm[s][i];
    for(i32 i=0;i<NCCOMB;i++) symCcomb16[s][i]=symCcomb[s][i];
  }
  pruneCpermSperm=(u8*)poolAlloc(nCpermClass*NSPERM);
  buildPairTable(NCPERM,&cpermMove[0][0],cpermClass,cpermSymToRep,cpermStab,nCpermClass,
                 NSPERM,&spermMove16[0][0],&symSperm16[0][0],
                 0,0,P2_MOVES,10,pruneCpermSperm,g_queue);
  pruneEpermCcomb=(u8*)poolAlloc(nEpermClass*NCCOMB);
  buildPairTable(NEPERM,&epermMove[0][0],epermClass,epermSymToRep,epermStab,nEpermClass,
                 NCCOMB,&ccombMove16[0][0],&symCcomb16[0][0],
                 0,0,P2_MOVES,10,pruneEpermCcomb,g_queue);
  initRawTables();
  buildPDB();
}

/* pruning tables expanded to raw coordinate indexing so lower-bound
 * lookups are single array reads */
static u8 *pruneTSraw;  /* [NTWIST*NSLICE] */
static u8 *pruneFSraw;  /* [NFLIP*NSLICE] */
static u8 *pruneCSraw;  /* [NCPERM*NSPERM] */
static u8 *pruneECraw;  /* [NEPERM*NCCOMB] */
static void initRawTables(void);

static void initRawTables(void){
  pruneTSraw=(u8*)poolAlloc(NTWIST*NSLICE);
  for(i32 tw=0;tw<NTWIST;tw++) for(i32 sl=0;sl<NSLICE;sl++)
    pruneTSraw[tw*NSLICE+sl]=pruneTwistSlice[twistClass[tw]*NSLICE+canonB(&symSlice[0][0],NSLICE,twistStab[tw],sl)];
  pruneFSraw=(u8*)poolAlloc(NFLIP*NSLICE);
  for(i32 f=0;f<NFLIP;f++) for(i32 sl=0;sl<NSLICE;sl++)
    pruneFSraw[f*NSLICE+sl]=pruneFlipSlice[canonFS(f,sl)];
  pruneCSraw=(u8*)poolAlloc(NCPERM*NSPERM);
  for(i32 cp=0;cp<NCPERM;cp++) for(i32 sp=0;sp<NSPERM;sp++)
    pruneCSraw[cp*NSPERM+sp]=pruneCpermSperm[cpermClass[cp]*NSPERM+canonB(&symSperm16[0][0],NSPERM,cpermStab[cp],sp)];
  pruneECraw=(u8*)poolAlloc(NEPERM*NCCOMB);
  for(i32 ep=0;ep<NEPERM;ep++) for(i32 cc=0;cc<NCCOMB;cc++)
    pruneECraw[ep*NCCOMB+cc]=pruneEpermCcomb[epermClass[ep]*NCCOMB+canonB(&symCcomb16[0][0],NCCOMB,epermStab[ep],cc)];
}

/* pattern database: exact phase-1 distance for (twist,flip,slice)
 * states within depth PDB_DEPTH of the goal, stored by canonical
 * triple under the symmetry action in a hash table. States absent
 * from the table have distance > PDB_DEPTH. */
#define PDB_DEPTH 8
#define PDB_BITS 24
#define PDB_SIZE (1u<<PDB_BITS)
static u32 *pdbKeys; /* canonical key+1, 0 = empty */
static u8 *pdbDist;
static i32 twistRepOfClass[4096];

static u32 pdbHash(u32 key){
  return (key*2654435761u)>>(32-PDB_BITS);
}
static u32 canonTriple(i32 twist,i32 flip,i32 slice){
  u16 mask=twistStab[twist];
  i32 best=NFLIP*NSLICE;
  for(i32 s=0;s<NSYM;s++) if(mask&(1u<<s)){
    i32 f2=(fsPerm[s][flip]^fsXor[s][slice]);
    i32 key=f2*NSLICE+symSlice[s][slice];
    if(key<best) best=key;
  }
  return (u32)twistClass[twist]*(NFLIP*NSLICE)+(u32)best;
}
static i32 pdbLookup(i32 twist,i32 flip,i32 slice){
  u32 key=canonTriple(twist,flip,slice);
  u32 h=pdbHash(key);
  while(1){
    u32 k=pdbKeys[h];
    if(k==0) return PDB_DEPTH+1;
    if(k==key+1) return pdbDist[h];
    h=(h+1)&(PDB_SIZE-1);
  }
}

static void buildPDB(void){
  pdbKeys=(u32*)poolAlloc(PDB_SIZE*4);
  pdbDist=(u8*)poolAlloc(PDB_SIZE);
  for(u32 i=0;i<PDB_SIZE;i++) pdbKeys[i]=0;
  for(i32 i=0;i<nTwistClass;i++) twistRepOfClass[i]=-1;
  for(i32 tw=0;tw<NTWIST;tw++) if(twistSymToRep[tw]==0) twistRepOfClass[twistClass[tw]]=tw;
  /* level-wise BFS over canonical triples */
  u32 *q=(u32*)poolAlloc(64*1024*1024);
  i32 qCap=64*1024*1024/4;
  u32 start=canonTriple(0,0,SLICE_GOAL);
  u32 h0=pdbHash(start);
  pdbKeys[h0]=start+1; pdbDist[h0]=0;
  q[0]=start;
  i32 fStart=0, fEnd=1;
  for(i32 d=0;d<PDB_DEPTH;d++){
    i32 nEnd=fEnd;
    for(i32 qi=fStart;qi<fEnd;qi++){
      u32 cur=q[qi];
      i32 sl=(i32)(cur%NSLICE);
      i32 fl=(i32)((cur/NSLICE)%NFLIP);
      i32 tw=twistRepOfClass[cur/(NSLICE*NFLIP)];
      for(i32 m=0;m<18;m++){
        u32 key=canonTriple(twistMove[tw][m],flipMove[fl][m],sliceMove[sl][m]);
        u32 h=pdbHash(key);
        i32 found=0;
        while(pdbKeys[h]!=0){ if(pdbKeys[h]==key+1){ found=1; break; } h=(h+1)&(PDB_SIZE-1); }
        if(!found){
          pdbKeys[h]=key+1; pdbDist[h]=(u8)(d+1);
          if(d+1<PDB_DEPTH&&nEnd<qCap) q[nEnd++]=key;
        }
      }
    }
    fStart=fEnd; fEnd=nEnd;
  }
}

static i32 lbPhase1(i32 twist,i32 flip,i32 slice){
  i32 a=pruneTSraw[twist*NSLICE+slice];
  i32 b=pruneFSraw[flip*NSLICE+slice];
  i32 c=pruneTwistFlip[twist*NFLIP+flip];
  i32 m=a>b?a:b; if(c>m) m=c;
  if(m<=PDB_DEPTH){
    i32 p=pdbLookup(twist,flip,slice);
    if(p>m) m=p;
  }
  return m;
}
static i32 lbPhase2(i32 cperm,i32 eperm,i32 sperm,i32 ccomb){
  i32 a=pruneCSraw[cperm*NSPERM+sperm];
  i32 b=pruneECraw[eperm*NCCOMB+ccomb];
  return a>b?a:b;
}

/* ------------------------------------------------------------------ */
/* Frames: relabelings that move the RL or FB axis onto the UD axis,  */
/* plus cube inversion.                                                */
/* ------------------------------------------------------------------ */

typedef struct {
  i32 mat[3][3];        /* rotation rho */
  i32 faceBack[6];      /* frame face -> original face */
  u8 faceletSrc[54];    /* frame facelet gj takes color rho(col[faceletSrc[gj]]) */
} Frame;

static Frame frames[3]; /* 0 = UD, 1 = RL, 2 = FB */

static void initFrames(void){
  /* rho matrices (rows): UD identity; RL: rotate about z by +90 deg
   * (x -> y); FB: rotate about x by -90 deg (z -> y) */
  static const i32 MATS[3][3][3]={
    {{1,0,0},{0,1,0},{0,0,1}},
    {{0,-1,0},{1,0,0},{0,0,1}},
    {{1,0,0},{0,0,1},{0,-1,0}}
  };
  for(i32 f=0;f<3;f++){
    for(i32 a=0;a<3;a++) for(i32 b=0;b<3;b++) frames[f].mat[a][b]=MATS[f][a][b];
    /* inverse rotation (transpose) */
    i32 inv[3][3];
    for(i32 a=0;a<3;a++) for(i32 b=0;b<3;b++) inv[a][b]=MATS[f][b][a];
    for(i32 face=0;face<6;face++){
      i32 n[3];
      for(i32 a=0;a<3;a++) n[a]=inv[a][0]*FACE_N[face][0]+inv[a][1]*FACE_N[face][1]+inv[a][2]*FACE_N[face][2];
      frames[f].faceBack[face]=faceOfNormal(n);
    }
    for(i32 fi=0;fi<54;fi++){
      i32 p[3],n[3];
      for(i32 a=0;a<3;a++){
        p[a]=MATS[f][a][0]*stickerPos[fi][0]+MATS[f][a][1]*stickerPos[fi][1]+MATS[f][a][2]*stickerPos[fi][2];
        n[a]=MATS[f][a][0]*stickerNrm[fi][0]+MATS[f][a][1]*stickerNrm[fi][1]+MATS[f][a][2]*stickerNrm[fi][2];
      }
      for(i32 gj=0;gj<54;gj++){
        if(stickerPos[gj][0]==p[0]&&stickerPos[gj][1]==p[1]&&stickerPos[gj][2]==p[2]&&
           stickerNrm[gj][0]==n[0]&&stickerNrm[gj][1]==n[1]&&stickerNrm[gj][2]==n[2]){
          frames[f].faceletSrc[gj]=(u8)fi;
          break;
        }
      }
    }
  }
}

/* relabel a cube into frame f: permute facelets and rename colors */
static void frameCube(const Cube *in, i32 f, Cube *out){
  u8 col[54], fcol[54];
  buildColors(in,col);
  for(i32 gj=0;gj<54;gj++){
    i32 c=col[frames[f].faceletSrc[gj]];
    i32 n[3];
    for(i32 a=0;a<3;a++) n[a]=frames[f].mat[a][0]*FACE_N[c][0]+frames[f].mat[a][1]*FACE_N[c][1]+frames[f].mat[a][2]*FACE_N[c][2];
    fcol[gj]=(u8)faceOfNormal(n);
  }
  parseCube(fcol,out);
}

static void cubeInverse(const Cube *in, Cube *out){
  for(i32 i=0;i<8;i++){ out->cp[in->cp[i]]=(u8)i; out->co[in->cp[i]]=(u8)((3-in->co[i])%3); }
  for(i32 i=0;i<12;i++){ out->ep[in->ep[i]]=(u8)i; out->eo[in->ep[i]]=in->eo[i]; }
}

static i32 invertMove(i32 m){
  i32 face=m/3, power=m%3;
  return face*3+((power==1)?1:((power==0)?2:0));
}

/* ------------------------------------------------------------------ */
/* Search                                                              */
/* ------------------------------------------------------------------ */

#define MAX_SOL 32
#define MAX_DEPTH1 14

static i64 g_nodes;
static i64 g_budget; /* nodes remaining for current slice */
#ifdef LOCAL_TEST
static i64 g_p1Nodes, g_p2Nodes, g_endpoints, g_p2Calls;
#endif

typedef struct {
  Cube start;          /* frame cube state (premove applied) */
  i32 frameIdx;        /* 0..2 axis */
  i32 inverse;         /* solve the inverse cube */
  u8 pre[2];           /* premoves prepended to the solution */
  i32 nPre;
  i32 twist, flip, slice;
  i32 lb1;
  i32 nextD1;          /* next phase-1 depth to enumerate */
  i32 exhausted;
  /* resumable DFS stack */
  struct { u16 twist, flip, slice; i8 prevFace; u8 moveIdx; u8 move; u8 lb; Cube cube; } stack[MAX_DEPTH1+2];
  i32 stackTop;        /* -1 = empty */
  i32 curLimit;
  /* buffered endpoints of the current level, processed in lb2 order */
  struct { u32 cperm, eperm; u8 sperm, ccomb, lb2, d1; u8 path[14]; } epBuf[2048];
  i32 epCount;
} Task;

static i32 g_bestLen;
static u8 g_bestMoves[MAX_SOL]; /* in original labeling */

static u32 *g_seen;
static u32 g_seenStore[10][1<<16];
static i32 seenContains(u32 key){
  u32 h=(key*2654435761u)>>16;
  for(i32 i=0;i<64;i++){
    u32 idx=(h+i)&0xFFFF;
    if(g_seen[idx]==0) return 0;
    if(g_seen[idx]==key+1) return 1;
  }
  return 0;
}
static void seenInsert(u32 key){
  u32 h=(key*2654435761u)>>16;
  for(i32 i=0;i<64;i++){
    u32 idx=(h+i)&0xFFFF;
    if(g_seen[idx]==0){ g_seen[idx]=key+1; return; }
    if(g_seen[idx]==key+1) return;
  }
}

/* phase-2 optimal search with iterative deepening; returns length or -1 */
static i32 p2Path[MAX_SOL];
static i32 dfs2(i32 cperm,i32 eperm,i32 sperm,i32 ccomb,i32 depth,i32 limit,i32 prevFace){
  if(g_budget<=0) return -1;
  g_nodes++; g_budget--;
#ifdef LOCAL_TEST
  g_p2Nodes++;
#endif
  if(cperm==0&&eperm==0&&sperm==0) return depth;
  if(depth>=limit) return -1;
  if(depth+lbPhase2(cperm,eperm,sperm,ccomb)>limit) return -1;
  for(i32 mi=0;mi<10;mi++){
    i32 m=P2_MOVES[mi];
    i32 face=m/3;
    if(face==prevFace) continue;
    if(prevFace>=0&&FACE_AXIS[face]==FACE_AXIS[prevFace]&&face<prevFace) continue;
    p2Path[depth]=m;
    i32 r=dfs2(cpermMove[cperm][m],epermMove[eperm][m],spermMove[sperm][m],ccombMove[ccomb][m],depth+1,limit,face);
    if(r>=0) return r;
    if(g_budget<=0) return -1;
  }
  return -1;
}

static i32 solvePhase2(i32 cperm,i32 eperm,i32 sperm,i32 ccomb,i32 cap){
  i32 lb=lbPhase2(cperm,eperm,sperm,ccomb);
  for(i32 limit=lb;limit<=cap;limit++){
    i32 r=dfs2(cperm,eperm,sperm,ccomb,0,limit,-1);
    if(r>=0) return r;
    if(g_budget<=0) return -1;
  }
  return -1;
}

/* verify a solution (original labeling) against the original cube */
static i32 verifySolution(const Cube *orig, const u8 *moves, i32 len){
  Cube c=*orig, nxt;
  for(i32 i=0;i<len;i++){ applyMoveCube(&c,moves[i],&nxt); c=nxt; }
  return cubeIsSolved(&c);
}

/* collect a phase-1 endpoint into the task buffer (phase-2 coords and
 * lower bound computed now; phase-2 runs at flush time, best first) */
static void collectEndpoint(Task *t, const u8 *path, i32 d1, const Cube *ec){
#ifdef LOCAL_TEST
  g_endpoints++;
#endif
  i32 cperm=cpermOf(ec), eperm=epermOf(ec), sperm=spermOf(ec), ccomb=ccombOf(ec);
  u32 key=((u32)cperm*40320u+(u32)eperm)*24u+(u32)sperm;
  if(seenContains(key)) return;
  i32 lb2=lbPhase2(cperm,eperm,sperm,ccomb);
  if(d1+t->nPre+lb2>=g_bestLen){ seenInsert(key); return; }
  if(t->epCount>=2048) return; /* flushed by caller before this happens */
  i32 i=t->epCount++;
  t->epBuf[i].cperm=(u32)cperm; t->epBuf[i].eperm=(u32)eperm;
  t->epBuf[i].sperm=(u8)sperm; t->epBuf[i].ccomb=(u8)ccomb;
  t->epBuf[i].lb2=(u8)lb2; t->epBuf[i].d1=(u8)d1;
  for(i32 k=0;k<d1;k++) t->epBuf[i].path[k]=path[k];
}

/* run phase 2 on buffered endpoints in increasing lb2 order; stops
 * when the node budget runs out, keeping the unprocessed tail */
static void flushEndpoints(Task *t, const Cube *orig){
  /* counting sort by lb2 */
  static i32 order[2048];
  i32 cnt[32]; for(i32 i=0;i<32;i++) cnt[i]=0;
  for(i32 i=0;i<t->epCount;i++) cnt[t->epBuf[i].lb2]++;
  i32 pos[32]; i32 acc=0;
  for(i32 i=0;i<32;i++){ pos[i]=acc; acc+=cnt[i]; }
  for(i32 i=0;i<t->epCount;i++) order[pos[t->epBuf[i].lb2]++]=i;
  i32 done=0;
  for(i32 oi=0;oi<t->epCount;oi++){
    i32 i=order[oi];
    i32 cperm=(i32)t->epBuf[i].cperm, eperm=(i32)t->epBuf[i].eperm;
    i32 sperm=t->epBuf[i].sperm, ccomb=t->epBuf[i].ccomb;
    i32 d1=t->epBuf[i].d1, lb2=t->epBuf[i].lb2;
    u32 key=((u32)cperm*40320u+(u32)eperm)*24u+(u32)sperm;
    if(seenContains(key)){ done++; continue; }
    if(d1+t->nPre+lb2>=g_bestLen){ seenInsert(key); done++; continue; }
    if(g_budget<=0) break;
    i32 p2cap=g_bestLen-d1-t->nPre-1;
    i32 r=solvePhase2(cperm,eperm,sperm,ccomb,p2cap);
    if(g_budget>0){ seenInsert(key); done++; }
    if(r<0) continue;
    /* assemble solution in frame labeling, then map back */
    u8 sol[MAX_SOL]; i32 len=0;
    for(i32 k=0;k<t->nPre;k++) sol[len++]=t->pre[k];
    for(i32 k=0;k<d1;k++) sol[len++]=t->epBuf[i].path[k];
    for(i32 k=0;k<r;k++) sol[len++]=(u8)p2Path[k];
    u8 mapped[MAX_SOL]; i32 mlen=0;
    if(t->inverse){
      for(i32 k=len-1;k>=0;k--) mapped[mlen++]=(u8)invertMove(sol[k]);
    }else{
      for(i32 k=0;k<len;k++) mapped[mlen++]=sol[k];
    }
    u8 orig2[MAX_SOL];
    for(i32 k=0;k<mlen;k++){
      i32 face=mapped[k]/3, power=mapped[k]%3;
      orig2[k]=(u8)(frames[t->frameIdx].faceBack[face]*3+power);
    }
    /* merge adjacent same-face moves at the phase boundary (and
     * anywhere else they occur) */
    i32 changed=1;
    while(changed){
      changed=0;
      for(i32 k=0;k+1<mlen;k++){
        if(orig2[k]/3==orig2[k+1]/3){
          i32 q1=(orig2[k]%3==0)?1:((orig2[k]%3==1)?2:3);
          i32 q2=(orig2[k+1]%3==0)?1:((orig2[k+1]%3==1)?2:3);
          i32 q=(q1+q2)%4;
          if(q==0){
            for(i32 j=k;j+2<mlen;j++) orig2[j]=orig2[j+2];
            mlen-=2;
          }else{
            orig2[k]=(u8)((orig2[k]/3)*3+(q==1?0:(q==2?1:2)));
            for(i32 j=k+1;j+1<mlen;j++) orig2[j]=orig2[j+1];
            mlen-=1;
          }
          changed=1;
          break;
        }
      }
    }
    if(mlen<g_bestLen&&verifySolution(orig,orig2,mlen)){
      g_bestLen=mlen;
      for(i32 k=0;k<mlen;k++) g_bestMoves[k]=orig2[k];
    }
  }
  /* keep unprocessed tail (budget exhausted mid-flush) */
  if(done<t->epCount){
    static i32 keep[2048];
    i32 nk=0;
    /* processed = first `done` in sorted order only if we broke early;
     * rebuild: mark processed indices */
    static u8 proc[2048];
    for(i32 i=0;i<t->epCount;i++) proc[i]=0;
    for(i32 oi=0;oi<done;oi++) proc[order[oi]]=1;
    for(i32 i=0;i<t->epCount;i++) if(!proc[i]) keep[nk++]=i;
    for(i32 k=0;k<nk;k++) t->epBuf[k]=t->epBuf[keep[k]];
    t->epCount=nk;
  }else{
    t->epCount=0;
  }
}

/* run a task's phase-1 enumeration for up to `slice` nodes */
static void runTask(Task *t, const Cube *orig, i64 slice){
  g_budget=slice;
  while(!t->exhausted&&g_budget>0){
    if(t->stackTop<0){
      /* start enumeration at depth nextD1; phase-1 distance never
       * exceeds 12, so deeper enumeration cannot help */
      if(t->nextD1+t->nPre>=g_bestLen||t->nextD1>12){ t->exhausted=1; break; }
      t->curLimit=t->nextD1;
      t->stackTop=0;
      t->stack[0].twist=(u16)t->twist;
      t->stack[0].flip=(u16)t->flip;
      t->stack[0].slice=(u16)t->slice;
      t->stack[0].prevFace=-1;
      t->stack[0].moveIdx=0;
      t->stack[0].move=0;
      t->stack[0].lb=(u8)lbPhase1(t->twist,t->flip,t->slice);
      t->stack[0].cube=t->start;
    }
    while(t->stackTop>=0&&g_budget>0){
      i32 depth=t->stackTop;
      i32 twist=t->stack[depth].twist;
      i32 flip=t->stack[depth].flip;
      i32 slice=t->stack[depth].slice;
      if(twist==0&&flip==0&&slice==SLICE_GOAL){
        if(depth==t->curLimit){
          u8 path[MAX_DEPTH1];
          for(i32 i=1;i<=depth;i++) path[i-1]=t->stack[i].move;
          collectEndpoint(t,path,depth,&t->stack[depth].cube);
          if(t->epCount>=2048) flushEndpoints(t,orig);
        }
        t->stackTop--;
        continue;
      }
      if(depth>=t->curLimit){ t->stackTop--; continue; }
      if(t->stack[depth].moveIdx>=18){ t->stackTop--; continue; }
      i32 m=t->stack[depth].moveIdx++;
      i32 face=m/3;
      i32 prevFace=t->stack[depth].prevFace;
      if(face==prevFace) continue;
      if(prevFace>=0&&FACE_AXIS[face]==FACE_AXIS[prevFace]&&face<prevFace) continue;
      i32 ctw=twistMove[twist][m], cfl=flipMove[flip][m], csl=sliceMove[slice][m];
      g_nodes++; g_budget--;
#ifdef LOCAL_TEST
      g_p1Nodes++;
#endif
      i32 clb=lbPhase1(ctw,cfl,csl);
      if(depth+1+clb>t->curLimit||depth+1+clb+t->nPre>=g_bestLen) continue;
      t->stackTop++;
      t->stack[t->stackTop].twist=(u16)ctw;
      t->stack[t->stackTop].flip=(u16)cfl;
      t->stack[t->stackTop].slice=(u16)csl;
      t->stack[t->stackTop].prevFace=(i8)face;
      t->stack[t->stackTop].moveIdx=0;
      t->stack[t->stackTop].move=(u8)m;
      t->stack[t->stackTop].lb=(u8)clb;
      applyMoveCube(&t->stack[depth].cube,m,&t->stack[t->stackTop].cube);
    }
    if(t->stackTop<0){
      flushEndpoints(t,orig);
      t->nextD1++;
      if(t->nextD1+t->nPre>=g_bestLen||t->nextD1>12) t->exhausted=1;
    }
  }
  flushEndpoints(t,orig);
}

/* ------------------------------------------------------------------ */
/* Top level                                                           */
/* ------------------------------------------------------------------ */

static u8 g_input[10*54];
static u8 g_output[10*64];

/* per-cube search state, kept across budget passes */
static Task g_tasks[10][208];
static i32 g_nt[10];
static Cube g_origC[10];
static i32 g_bestLenC[10];
static u8 g_bestMovesC[10][MAX_SOL];
static i32 g_minBound[10];

static void cubeInit(i32 ci, const Cube *orig){
  g_origC[ci]=*orig;
  g_seen=g_seenStore[ci];
  for(i32 k=0;k<(1<<16);k++) g_seen[k]=0;
  Task *tasks=g_tasks[ci];
  i32 nt=0;
  for(i32 f=0;f<3;f++){
    Cube fc; frameCube(orig,f,&fc);
    for(i32 inv=0;inv<2;inv++){
      Cube base;
      if(inv) cubeInverse(&fc,&base); else base=fc;
      for(i32 pre=-1;pre<10;pre++){
        Task *t=&tasks[nt++];
        t->start=base;
        t->nPre=0;
        if(pre>=0){
          Cube tmp;
          applyMoveCube(&base,P2_MOVES[pre],&tmp);
          t->start=tmp;
          t->pre[0]=(u8)P2_MOVES[pre];
          t->nPre=1;
        }
        t->frameIdx=f; t->inverse=inv;
        t->twist=twistOf(&t->start);
        t->flip=flipOf(&t->start);
        t->slice=sliceOf(&t->start);
        t->lb1=lbPhase1(t->twist,t->flip,t->slice);
        t->nextD1=t->lb1;
        t->exhausted=0;
        t->stackTop=-1;
        t->curLimit=0;
        t->epCount=0;
      }
      /* depth-2 premoves on the UD frame only */
      if(f==0){
        for(i32 a=0;a<10;a++) for(i32 b=0;b<10;b++){
          i32 ma=P2_MOVES[a], mb=P2_MOVES[b];
          if(ma/3==mb/3) continue;
          if(FACE_AXIS[ma/3]==FACE_AXIS[mb/3]&&mb/3<ma/3) continue;
          Task *t=&tasks[nt++];
          Cube tmp,tmp2;
          applyMoveCube(&base,ma,&tmp);
          applyMoveCube(&tmp,mb,&tmp2);
          t->start=tmp2;
          t->pre[0]=(u8)ma; t->pre[1]=(u8)mb; t->nPre=2;
          t->frameIdx=f; t->inverse=inv;
          t->twist=twistOf(&t->start);
          t->flip=flipOf(&t->start);
          t->slice=sliceOf(&t->start);
          t->lb1=lbPhase1(t->twist,t->flip,t->slice);
          t->nextD1=t->lb1;
          t->exhausted=0;
          t->stackTop=-1;
          t->curLimit=0;
          t->epCount=0;
        }
      }
    }
  }
  g_nt[ci]=nt;
  /* order tasks by increasing total lower bound (phase-1 bound plus
   * premove count): the most promising variants get budget first */
  for(i32 i=0;i<nt;i++) for(i32 j=i+1;j<nt;j++)
    if(tasks[j].lb1+tasks[j].nPre<tasks[i].lb1+tasks[i].nPre){ Task tmp=tasks[i]; tasks[i]=tasks[j]; tasks[j]=tmp; }
  g_minBound[ci]=tasks[0].lb1+tasks[0].nPre;
  g_bestLenC[ci]=MAX_SOL;
}

static void cubeRun(i32 ci, i64 cubeBudget){
  Task *tasks=g_tasks[ci];
  i32 nt=g_nt[ci];
  const Cube *orig=&g_origC[ci];
  g_seen=g_seenStore[ci];
  g_bestLen=g_bestLenC[ci];
  for(i32 k=0;k<MAX_SOL;k++) g_bestMoves[k]=g_bestMovesC[ci][k];
  i64 spent0=g_nodes;
  /* rounds: equal slices to active tasks, larger slices to tasks whose
   * next depth still has room below the incumbent */
  while(g_nodes-spent0<cubeBudget){
    i32 anyActive=0;
    for(i32 i=0;i<nt;i++) if(!tasks[i].exhausted) anyActive=1;
    if(!anyActive) break;
    for(i32 i=0;i<nt;i++){
      Task *t=&tasks[i];
      if(t->exhausted) continue;
      i64 remain=cubeBudget-(g_nodes-spent0);
      if(remain<=0) break;
      i32 gap=g_bestLen-t->nPre-t->nextD1;
      if(gap<=0){ t->exhausted=1; continue; }
      i64 slice=2000000+(i64)gap*400000;
      if(slice>remain) slice=remain;
      runTask(t,orig,slice);
    }
  }
  g_bestLenC[ci]=g_bestLen;
  for(i32 k=0;k<MAX_SOL;k++) g_bestMovesC[ci][k]=g_bestMoves[k];
}

static void cubeFinish(i32 ci){
  /* safety net: enumeration at depth <= 12 always reaches G1, so an
   * incumbent must exist; if the budget somehow ran out first, finish
   * the first task without a node limit */
  if(g_bestLenC[ci]>=MAX_SOL){
    g_tasks[ci][0].exhausted=0;
    cubeRun(ci,1LL<<60);
  }
}

static i32 g_inited=0;
void init(void){
  if(g_inited) return;
  g_inited=1;
  initGeometry();
  initBinom();
  initMoves();
  initCoordMoves();
  initSymmetries();
  initSymCoords();
  initPruning();
  initFrames();
}

u8 *inputPtr(void){ return g_input; }
u8 *outputPtr(void){ return g_output; }
i64 getNodes(void){ return g_nodes; }

/* solveAll: g_input holds 10 cubes as 54 ASCII face letters each.
 * g_output: per cube, byte 0 = solution length, then move indices. */
void solveAll(i32 totalBudget){
  init();
  g_nodes=0;
  Cube cubes[10];
  for(i32 i=0;i<10;i++){
    u8 col[54];
    for(i32 k=0;k<54;k++){
      u8 ch=g_input[i*54+k];
      i32 f=(ch=='U')?0:(ch=='R')?1:(ch=='F')?2:(ch=='D')?3:(ch=='L')?4:5;
      col[k]=(u8)f;
    }
    parseCube(col,&cubes[i]);
  }
  for(i32 i=0;i<10;i++) cubeInit(i,&cubes[i]);
  /* pass 1: equal share; pass 2: remaining budget weighted by the
   * gap between the incumbent and the cube's lower bound, so cubes
   * with more headroom get more search */
  i64 pass1=totalBudget/50;
  for(i32 i=0;i<10;i++) cubeRun(i,pass1);
  i64 remain=totalBudget-g_nodes;
  i64 wsum=0; i64 w[10];
  for(i32 i=0;i<10;i++){
    i32 gap=g_bestLenC[i]-g_minBound[i];
    w[i]=gap>0?(i64)gap*gap:1;
    wsum+=w[i];
  }
  for(i32 i=0;i<10;i++){
    i64 b=remain*w[i]/wsum;
    cubeRun(i,b);
  }
  for(i32 i=0;i<10;i++){
    cubeFinish(i);
    g_output[i*64]=(u8)g_bestLenC[i];
    for(i32 k=0;k<g_bestLenC[i];k++) g_output[i*64+1+k]=g_bestMovesC[i][k];
  }
}

#ifndef LOCAL_TEST
/* minimal libc replacements for -nostdlib WASM builds (compiled with
 * -fno-builtin so these loops are not turned into calls to themselves) */
void *memcpy(void *dst,const void *src,unsigned long n){
  u8 *d=(u8*)dst; const u8 *s=(const u8*)src;
  for(unsigned long i=0;i<n;i++) d[i]=s[i];
  return dst;
}
void *memset(void *dst,int v,unsigned long n){
  u8 *d=(u8*)dst;
  for(unsigned long i=0;i<n;i++) d[i]=(u8)v;
  return dst;
}
void *memmove(void *dst,const void *src,unsigned long n){
  u8 *d=(u8*)dst; const u8 *s=(const u8*)src;
  if(d<s){ for(unsigned long i=0;i<n;i++) d[i]=s[i]; }
  else { for(unsigned long i=n;i>0;i--) d[i-1]=s[i-1]; }
  return dst;
}
#endif
