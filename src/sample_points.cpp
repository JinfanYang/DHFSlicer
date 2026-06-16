#include "sample_points.h"



void sample_points(
	std::string filename,
	int num_sample_points,
	Eigen::MatrixXd ray_points)
{

	MyMesh m;

	const char* file = filename.c_str();

	vcg::tri::io::ImporterOBJ<MyMesh>::Info myInfo;
	if (vcg::tri::io::ImporterOBJ<MyMesh>::Open(m, file, myInfo) != 0)
	{
		printf("Error reading file  %s\n", filename.c_str());
		exit(0);
	}
	vcg::tri::SurfaceSampling<MyMesh, vcg::tri::TrivialSampler<MyMesh>>::SamplingRandomGenerator().initialize(time(0));


	//----------------------------------------------------------------------
	// Basic Sample of a mesh surface
	// Build a point cloud with points with a plain poisson disk distribution

	/*
	int t0 = clock();
	std::vector<vcg::Point3f> pointVec;
	float rad = 0;

	vcg::tri::PoissonSampling<MyMesh>(m, pointVec, num_sample_points, rad);
	int t1 = clock();
	
	MyMesh BasicPoissonMesh;
	vcg::tri::BuildMeshFromCoordVector(BasicPoissonMesh, pointVec);

	vcg::tri::io::ExporterOFF<MyMesh>::Save(BasicPoissonMesh, "BasicPoissonMesh.off");
	printf("Computed a basic poisson disk distribution of %i vertices radius is %6.3f in %5.2f sec\n", BasicPoissonMesh.VN(), rad, float(t1 - t0) / CLOCKS_PER_SEC);
	*/


	//---------------------------------------------------------------------- 
	int t2 = clock();
	MyMesh rndM;
	vcg::tri::MeshSampler<MyMesh> mrs(rndM);

	vcg::tri::SurfaceSampling<MyMesh, vcg::tri::MeshSampler<MyMesh>>::VertexUniform(m, mrs, num_sample_points);
	int t3 = clock();

	vcg::tri::io::ExporterOFF<MyMesh>::Save(rndM, "RandomMesh.off");
	printf("Sampled %i vertices in %5.2f\n", rndM.VN(), float(t3 - t2) / float(CLOCKS_PER_SEC));

}

