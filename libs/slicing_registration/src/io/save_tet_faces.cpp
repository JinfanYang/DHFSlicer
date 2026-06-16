#include "save_tet_faces.h"
#include "../tet_face_vids.h"
#include "saveOBJ.h"

using namespace io;

bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &T,
             const std::vector<TetFace> &faces)
{
    Eigen::MatrixXi F(faces.size(), 3);
    for(int i = 0; i < faces.size(); ++i)
    {
        const TetFace &face = faces.at(i);

        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);
        F.row(i) << faceVIDs[0], faceVIDs[1], faceVIDs[2];
    }

    return saveOBJ(fn, V, F);
}
