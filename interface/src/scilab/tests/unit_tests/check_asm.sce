// Copyright (C) 2009-2020 Yann Colette
// 
//  This file is a part of GetFEM++
// 
//  GetFEM++  is  free software;  you  can  redistribute  it  and/or modify it
//  under  the  terms  of the  GNU  Lesser General Public License as published
//  by  the  Free Software Foundation;  either version 3 of the License,  or
//  (at your option) any later version along with the GCC Runtime Library
//  Exception either version 3.1 or (at your option) any later version.
//  This program  is  distributed  in  the  hope  that it will be useful,  but
//  WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
//  or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
//  License and GCC Runtime Library Exception for more details.
//  You  should  have received a copy of the GNU Lesser General Public License
//  along  with  this program;  if not, write to the Free Software Foundation,
//  Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301, USA.

gf_workspace('clear all');

p = [0 1 0 1.5;
     0 0 1 1];
t = [1 2 3 0; 
     2 3 4 0]';
m = gf_mesh('pt2D',p,t);

mf  = gf_mesh_fem(m,1);
mim = gf_mesh_im(m,gf_integ('IM_EXACT_SIMPLEX(2)'));

mf3 = gf_mesh_fem(m,3);
gf_mesh_fem_set(mf,'fem',gf_fem('FEM_PK(2,1)'));
gf_mesh_fem_set(mf3,'fem',gf_fem('FEM_PK(2,2)'));
gf_mesh_im_set(mim,'integ',gf_integ('IM_TRIANGLE(3)'));
nbd = gf_mesh_fem_get(mf, 'nbdof'); nbd3 = gf_mesh_fem_get(mf3, 'nbdof');
// (the low-level 'volumic'/'boundary' assembly was removed in GetFEM 6.0)
v = gf_asm('generic', mim, 1, 'Test_u', -1, 'u', 1, mf, zeros(nbd,1))
asserterr('gf_asm(''generic'', mim, 1, ''Test_w'', -1, ''u'', 1, mf, zeros(nbd,1))');

a = gf_compute(mf,v','l2 norm',mim);
b = gf_compute(mf,1*%i*v','l2 norm',mim);
gfassert('a==b');

a = gf_compute(mf,v','h1 norm',mim);
b = gf_compute(mf,1*%i*v','h1 norm',mim);
gfassert('a==b');

X=gf_asm('generic', mim, 2, 'Test_u*Test2_u', -1, 'u', 1, mf, zeros(nbd,1));
gfassert('max(abs((X-X'')))<1e-15');

X=gf_asm('generic', mim, 2, '(Grad_Test_u(1)+Grad_Test_u(2))*(Test2_w(1)+Test2_w(2)+Test2_w(3))', -1, 'u', 1, mf, zeros(nbd,1), 'w', 1, mf3, zeros(nbd3,1), 'select_output', 'u', 'w');
gfassert('size(X)==[4 27]');

X=gf_asm('generic', mim, 2, 'Hess_Test_u:Hess_Test2_u', -1, 'u', 1, mf, zeros(nbd,1));
gfassert('max(max(abs(X)))==0');

H = [0.1 0.1 0 0; 
     0   0   0 0; 
     0   0   0 1]; 
R = [4 0 1];

[HH,RR]=gf_spmat_get(sparse(H),'dirichlet nullspace',R);
disp(full(HH))
disp(full(RR))
gfassert('max(max(abs(full(HH)-[0 -sqrt(2)/2; 0 sqrt(2)/2; 1 0; 0 0]))) < 1e-15');
gfassert('max(abs(RR-[20 20 0 1]))<1e-14');

