////////program to voxelize a vtk-polydata-mesh into a itk-voxel-image
////////supposingly quicker than pure vtk: http://www.cmake.org/Wiki/VTK/Examples/PolyDataToImageData
//allocating image before voxelization

//#include <itkImage.h>
//#include <itkQuadEdgeMesh.h>
#include <itkVTKPolyDataReader.h> //can only read ASCII legacy VTK-files containing only triangles!!!
#include <itkTriangleMeshToBinaryImageFilter.h>
#include <itkImageFileWriter.h>
#include "itkFilterWatcher2.h"


int main( int argc, char *argv[] ){


    if( argc != 9 )
        {
        std::cerr << "Usage: " << argv[0];
        std::cerr << " input_VTKpolydata-mesh";
        std::cerr << " outputImage";
        std::cerr << " dx dy dz ox oy oz";
        std::cerr << std::endl;  
        return EXIT_FAILURE;
        }



    typedef unsigned char  PixelType;
    const unsigned int    Dimension = 3;

    //typedef itk::DefaultDynamicMeshTraits<double, 3, 3,double,double> TriangleMeshTraits;
    //typedef itk::Mesh<double,3, TriangleMeshTraits> TriangleMeshType;

    //typedef itk::QuadEdgeMesh< float, Dimension >   MeshType;

    typedef itk::Mesh< double, 3 > MeshType;

    typedef itk::Image< PixelType, Dimension >       ImageType;


    typedef itk::VTKPolyDataReader<MeshType> VTKmeshreaderType;


    VTKmeshreaderType::Pointer meshReader = VTKmeshreaderType::New();
    meshReader->SetFileName(argv[1]);
    
    std::cout << "Reading: " << argv[1] << std::endl;
    try
        {
        meshReader->Update();
        }
    catch( itk::ExceptionObject & excp )
        {
        std::cerr << "Exception: " << excp << std::endl;
        return EXIT_FAILURE;
        }

    std::cout << "Read: " << argv[1] << std::endl;


   // Set Size, Spacing and origin
    ImageType::SizeType size;
    size[ 0 ] = atoi(argv[3]);
    size[ 1 ] = atoi(argv[4]);
    size[ 2 ] = atoi(argv[5]);
 
    ImageType::SpacingType spacing;
    spacing[0] =  1; //100.0 / size[0];
    spacing[1] =  1; //100.0 / size[1];
    spacing[2] =  1; //100.0 / size[2];
 
    ImageType::PointType origin;
    origin[0]= atoi(argv[6]);
    origin[1]= atoi(argv[7]);
    origin[2]= atoi(argv[8]);
 
    //allocate the output image 
    ImageType::Pointer output = ImageType::New();

    output->SetRegions(size);
    output->SetSpacing(spacing);
    output->SetOrigin(origin);
    //output->SetRegions(meshReader->GetOutput()->GetRequestedRegion());
    output->Allocate();

    std::cout << "Image allocated!" << std::endl;

    //Set Inside/Outside voxel value
    const PixelType empty  = 0;
    const PixelType fill =  255;



    typedef itk::TriangleMeshToBinaryImageFilter<MeshType, ImageType> MeshFilterType;
    MeshFilterType::Pointer meshFilter = MeshFilterType::New();

    meshFilter->SetInput(meshReader->GetOutput());
    meshFilter->SetInfoImage(output); //
    meshFilter->SetTolerance (1.0);
    meshFilter->SetInsideValue(fill);
    meshFilter->SetOutsideValue(empty);
    FilterWatcher watcher(meshFilter, "filter");

    // Write the image
    typedef itk::ImageFileWriter< ImageType >     WriterType;
    WriterType::Pointer writer = WriterType::New();

    writer->SetFileName(argv[2]);
    writer->SetInput(meshFilter->GetOutput());
    try
        {
        writer->Update();
        }
    catch( itk::ExceptionObject & excp )
        {
        std::cerr << excp << std::endl;
        return EXIT_FAILURE;
        }


    return EXIT_SUCCESS;
    }

