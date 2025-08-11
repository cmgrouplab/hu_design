//Obtian and print out the slices of 3D medium
//Version 1.0, 2007/07/26

using namespace std;

#include <iostream>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
//#include "3dconst.h"
#include <fstream>


#define MAXX 128  //linear size of the system
#define MAXY 100000
#define Nt MAXX/2 //MAXX/2 sample length

//#define N MAXX*MAXX*MAXX //total number of design variables
int NP;
double fr;


#define K 1 //this is the number of cell along each direction, one can produce large packings 


int config[MAXX][MAXX][MAXX];
int surface[MAXX][MAXX][MAXX]; // same config. with surface indicated by "25"
int Fconfig[K*MAXX][K*MAXX][K*MAXX]; //larger Material Sample by stacking the small periodic ones


int ind_slice_X;
int ind_slice_Y;
int ind_slice_Z;


//****************************************

void read_parameter()
{
//  cout<<"total number of black pixels: NP = "; cin>>NP; cout<<endl;
  NP = 524288;

  fr = (double)NP/((double)(MAXX*MAXX*MAXX));
  cout<<"volume fraction fr = "<<fr<<endl;

  cout<<"position of X slice ind_slice_X = "; cin>>ind_slice_X; cout<<endl;
  cout<<"position of Y slice ind_slice_Y = "; cin>>ind_slice_Y; cout<<endl;
  cout<<"position of Z slice ind_slice_Z = "; cin>>ind_slice_Z; cout<<endl;
}


void read_config()
{

  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      for(int k=0; k<MAXX; k++)
	config[i][j][k] = 0;


  FILE* fp;

  if((fp = fopen("Fconfig.txt","r"))==NULL)
    {
      printf("Can not open Fconfig.txt file! Abort!\n");
      exit(1);
    }

  int indx;
  int indy;
  int indz;

  for(int i=0; i<NP; i++)
    {
      fscanf(fp, "%d", &indx);
      fscanf(fp, "%d", &indy);
      fscanf(fp, "%d", &indz);

      config[indx][indy][indz] = 1;
    }
}




void sliceX(int index)
{
  FILE* fp = fopen("sliceX.txt","a");

  fprintf(fp, "#Slice %d with normal along X direction\n", index);

  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      {
	if(config[index][i][j] == 1)
	  fprintf(fp, "%d \t %d \n", i, j);
      }

  fprintf(fp, "\n");

  fclose(fp);
}

void sliceY(int index)
{
  FILE* fp = fopen("sliceY.txt","a");

  fprintf(fp, "#Slice %d with normal along Y direction\n", index);

  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      {
	if(config[i][index][j] == 1)
	  fprintf(fp, "%d \t %d \n", i, j);
      }

  fprintf(fp, "\n");

  fclose(fp);
}

void sliceZ(int index)
{
  FILE* fp = fopen("sliceZ.txt","a");

  fprintf(fp,"#Slice %d with normal along Z direction\n", index);

  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      {
	if(config[i][j][index] == 1)
	  fprintf(fp, "%d \t %d \n", i, j);
      }

  fprintf(fp, "\n");

  fclose(fp);
}


void ALsliceX()
{
  for(int i=0; i<MAXX; i++)
    sliceX(i);
}

void ALsliceY()
{
  for(int i=0; i<MAXX; i++)
    sliceY(i);
}

void ALsliceZ()
{
  for(int i=0; i<MAXX; i++)
    sliceZ(i);
}


void GetSurface()
{
  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      for(int k=0; k<MAXX; k++)
	surface[i][j][k] = 25*config[i][j][k]; //change the value for volume rendering convenience...


 for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      for(int k=0; k<MAXX; k++)
	{
	  int IS = config[i+1][j][k]+config[i-1][j][k]+config[i][j+1][k]+config[i][j-1][k]+config[i][j][k+1]+config[i][j][k-1];

	  if(IS<6 && config[i][j][k]==1) surface[i][j][k] = 50;
	}
}


void LargeSample() //repeat the small sample to form a large one
{
   for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      for(int k=0; k<MAXX; k++) //for each voxel
	{
	  for(int m=0; m<K; m++) //for each large box
	    for(int n=0; n<K; n++)
	      for(int l=0; l<K; l++)
		{
		  //Fconfig[i+m*MAXX][j+n*MAXX][k+l*MAXX] = surface[i][j][k];
		  Fconfig[i+m*MAXX][j+n*MAXX][k+l*MAXX] = config[i][j][k];
		}

	}
}

void WriteData()
{

  FILE* pFile;
  pFile = fopen("volume.dat","wb");
  fwrite(Fconfig, sizeof(Fconfig[0][0][0]), sizeof(Fconfig), pFile);
  fclose(pFile);
}

void write_vtk()
{
  ofstream fout;
  fout.open("volume.vtk");

  fout<<"# vtk DataFile Version 2.0"<<endl;
  fout<<"Volume example"<<endl;
  fout<<"ASCII"<<endl;
  fout<<"DATASET STRUCTURED_POINTS"<<endl;
  fout<<"DIMENSIONS "<<MAXX<<" "<<MAXX<<" "<<MAXX<<endl;
  fout<<"ASPECT_RATIO 1 1 1"<<endl;
  fout<<"ORIGIN 0 0 0"<<endl;
  fout<<"POINT_DATA "<<(MAXX)*(MAXX)*(MAXX)<<endl;
  fout<<"SCALARS volume_scalars UNSIGNED_CHAR 1"<<endl;
  fout<<"LOOKUP_TABLE default"<<endl;

  for(int i=0; i<MAXX; i++)
    for(int j=0; j<MAXX; j++)
      for(int k=0; k<MAXX; k++)
	{
	  fout<<50*Fconfig[i][j][k]<<endl;
	}

  fout.close();
  
}


int main()
{
  read_parameter();

  read_config();

  //sliceX(ind_slice_X);

  //sliceY(ind_slice_Y);

  //sliceZ(ind_slice_Z);

  //ALsliceZ();

  //GetSurface();

  LargeSample();

  //WriteData();
  
  write_vtk(); 

  return 0;

}

