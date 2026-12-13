/** \cond LICENSE
 * Copyright (C) 2015 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of Easy3D. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan.
 *      Easy3D: a lightweight, easy-to-use, and efficient C++ library
 *      for processing and rendering 3D data.
 *      Journal of Open Source Software, 6(64), 3255, 2021.
 * ------------------------------------------------------------------
 *
 * Easy3D is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License Version 3
 * as published by the Free Software Foundation.
 *
 * Easy3D is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 \endcond */


#include <easy3d/fileio/surface_mesh_io.h>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include <easy3d/core/surface_mesh.h>


namespace easy3d {

	namespace io {

#if 1
		// A face of a non-manifold input (an edge or a vertex shared by more than two faces) cannot
		// be added to the mesh as it is. SurfaceMeshBuilder, in the newer Easy3D, copies some
		// vertices while it builds the mesh, so that every face is kept. The copy in this project
		// has no such builder, so a copied vertex is added here, at the same position, and the face
		// is added again.
		static bool appears_once(const std::vector<SurfaceMesh::Vertex>& vertices, std::size_t pos) {
			for (std::size_t i = 0; i < vertices.size(); ++i) {
				if (i != pos && vertices[i] == vertices[pos])
					return false;
			}
			return true;
		}

		static SurfaceMesh::Face add_face_keeping_vertices(SurfaceMesh* mesh, std::vector<SurfaceMesh::Vertex>& vertices) {
			// A face with an out-of-range index or with less than 3 vertices stays invalid. Do not read
			// a position for such a vertex: the mesh has no data at that index.
			if (vertices.size() < 3)
				return SurfaceMesh::Face();
			for (std::size_t i = 0; i < vertices.size(); ++i) {
				if (!mesh->is_valid(vertices[i]))
					return SurfaceMesh::Face();
				// A copy of a vertex that the face names twice cannot make the face valid either.
				if (!appears_once(vertices, i))
					return SurfaceMesh::Face();
			}

			SurfaceMesh::Face face = mesh->add_face(vertices);
			for (std::size_t i = 0; i < vertices.size() && !face.is_valid(); ++i) {
				vertices[i] = mesh->add_vertex(mesh->position(vertices[i]));
				face = mesh->add_face(vertices);
			}
			return face;
		}

		bool load_obj(const std::string& file_name, SurfaceMesh* mesh)
		{
			if (!mesh) {
				std::cerr << "null mesh pointer" << std::endl;
				return false;
			}

			float  x, y, z;
			std::vector<SurfaceMesh::Vertex>  vertices;
			std::vector<vec2> all_tex_coords;   //individual texture coordinates
			std::vector<int> halfedge_tex_idx; //texture coordinates sorted for halfedges
			bool with_tex_coord = false;

			// clear mesh
			mesh->clear();

			// Created only when the file has texture coordinates. A mesh whose file has none must not
			// carry a property of zeros: a save would write "vt 0 0" lines, and a viewer would then
			// draw the mesh with those coordinates.
			SurfaceMesh::HalfedgeProperty <vec2> tex_coords;

			// open file (in ASCII mode)
			std::ifstream in(file_name.c_str());
			if (!in) {
				std::cerr << "count not open file \'" << file_name << "\'" << std::endl;
				return false;
			}

			// A face can be longer than a fixed buffer (a face with many vertices), so each line is
			// read as a whole. The parser below writes '\0' into the line, so it works on a copy.
			std::string line;
			std::vector<char> buffer;

			// parse line by line (currently only supports vertex positions & faces
			while (std::getline(in, line))
			{
				buffer.assign(line.begin(), line.end());
				buffer.push_back('\0');
				char* s = buffer.data();

				// comment
				if (s[0] == '#' || isspace(s[0])) continue;

				// vertex
				else if (strncmp(s, "v ", 2) == 0)
				{
					if (sscanf(s, "v %f %f %f", &x, &y, &z))
					{
						mesh->add_vertex(vec3(x, y, z));
					}
				}
				// normal
				else if (strncmp(s, "vn ", 3) == 0)
				{
					if (sscanf(s, "vn %f %f %f", &x, &y, &z))
					{
						// problematic as it can be either a vertex property when interpolated
						// or a halfedge property for hard edges
					}
				}

				// texture coordinate
				else if (strncmp(s, "vt ", 3) == 0)
				{
					if (sscanf(s, "vt %f %f", &x, &y))
					{
						all_tex_coords.push_back(vec2(x, y));
					}
				}

				// face
				else if (strncmp(s, "f ", 2) == 0)
				{
					int component(0), nV(0);
					bool endOfVertex(false);
					char *p0, *p1(s + 1);

					vertices.clear();
					halfedge_tex_idx.clear();

					// skip white-spaces
					while (*p1 == ' ') ++p1;

					while (p1)
					{
						p0 = p1;

						// overwrite next separator

						// skip '/', '\n', ' ', '\0', '\r' <-- don't forget Windows
						while (*p1 != '/' && *p1 != '\r' && *p1 != '\n' && *p1 != ' ' && *p1 != '\0') ++p1;

						// detect end of vertex
						if (*p1 != '/')
						{
							endOfVertex = true;
						}

						// replace separator by '\0'
						if (*p1 != '\0')
						{
							*p1 = '\0';
							p1++; // point to next token
						}

						// detect end of line and break
						if (*p1 == '\0' || *p1 == '\n')
						{
							p1 = 0;
						}

						// read next vertex component
						if (*p0 != '\0')
						{
							switch (component)
							{
							case 0: // vertex
							{
								vertices.push_back(SurfaceMesh::Vertex(atoi(p0) - 1));
								break;
							}
							case 1: // texture coord
							{
								int idx = atoi(p0) - 1;
								halfedge_tex_idx.push_back(idx);
								with_tex_coord = true;
								break;
							}
							case 2: // normal
								break;
							}
						}

						++component;

						if (endOfVertex)
						{
							component = 0;
							nV++;
							endOfVertex = false;
						}
					}

					SurfaceMesh::Face f = add_face_keeping_vertices(mesh, vertices);


					// add texture coordinates
					// A face can name more texture coordinates than the file stores (the file has no
					// "vt" line), and a face cannot be added when it repeats a vertex. Such a face is
					// read without texture coordinates.
					if (with_tex_coord && f.is_valid())
					{
						if (!tex_coords)   // the first face that has texture coordinates
							tex_coords = mesh->halfedge_property<vec2>("h:texcoord");
						SurfaceMesh::HalfedgeAroundFaceCirculator h_fit = mesh->halfedges(f);
						SurfaceMesh::HalfedgeAroundFaceCirculator h_end = h_fit;
						unsigned v_idx = 0;
						do
						{
							if (v_idx >= halfedge_tex_idx.size())
								break;
							const int tex_idx = halfedge_tex_idx[v_idx];
							if (tex_idx >= 0 && tex_idx < static_cast<int>(all_tex_coords.size()))
								tex_coords[*h_fit] = all_tex_coords[tex_idx];
							++v_idx;
							++h_fit;
						} while (h_fit != h_end);
					}
				}
			}

			return mesh->n_faces() > 0;
		}
#else // use the tokenizer
		bool load_obj(const std::string& file_name, SurfaceMesh* mesh)
		{
			if (!mesh) {
				std::cerr << "null mesh pointer" << std::endl;
				return false;
			}

			// open file (in binary mode)
			FILE* fp = nullptr;
			if ((fopen_s(&fp, file_name.c_str(), "rb") != 0) || (fp == nullptr)) {
				std::cerr << "count not open file \'" << file_name << "\'" << std::endl;
				return false;
			}

			fseek(fp, 0, SEEK_END);
			std::size_t length = ftell(fp);
			fseek(fp, 0, SEEK_SET);

			char *data = new char[length + 1];
			fread(data, 1, length, fp);
			fclose(fp);
			data[length] = '\0';

#ifndef NDEBUG
			fprintf(stderr, "Read file '%s', %zd bytes\n", file_name.c_str(), length);
#endif

			float val[4];
			int32_t idx[3][3];
			int32_t match;
			char format = 0;
			bool vtx4Comp = false;
			bool tex3Comp = false;
			std::vector<SurfaceMesh::Vertex>  vertices;
			std::vector<vec2> all_tex_coords;   //individual texture coordinates
			std::vector<int> halfedge_tex_idx; //texture coordinates sorted for halfedges
			bool with_tex_coord = false;

			// clear mesh
			mesh->clear();

			// Created only when the file has texture coordinates. A mesh whose file has none must not
			// carry a property of zeros: a save would write "vt 0 0" lines, and a viewer would then
			// draw the mesh with those coordinates.
			SurfaceMesh::HalfedgeProperty <vec2> tex_coords;

			NvTokenizer tok(data, "/");
#ifndef NDEBUG
			tok.setVerbose();
#endif

			// parse line by line (currently only supports vertex positions & faces
			while (!tok.atEOF())
			{
				if (!tok.readToken()) {
					tok.consumeToEOL();
					continue; // likely EOL we didn't explicitly handle?
				}


				const char* tmp = tok.getLastTokenPtr();
				switch (tmp[0]) {
				case '#':
					//comment line, eat the remainder
					tok.consumeToEOL();
					break;
				case 'v':
					switch (tmp[1]) {
					case '\0': //vertex, 3 or 4 components
						val[3] = 1.0f;  //default w coordinate
						match = tok.getTokenFloatArray(val, 4);
						mesh->add_vertex(vec3(val));
						vtx4Comp |= (match == 4);
						assert(match > 2 && match < 5);
						break;
					case 'n': //normal, 3 components
						match = tok.getTokenFloatArray(val, 3);
						// problematic as it can be either a vertex property when interpolated
						// or a halfedge property for hard edges
						assert(match == 3);
						break;
					case 't': //texcoord, 2 or 3 components
						val[2] = 0.0f;  //default r coordinate
						match = tok.getTokenFloatArray(val, 3);
						all_tex_coords.push_back(vec2(val[0], val[1]));
						tex3Comp |= (match == 3);
						assert(match > 1 && match < 4);
						break;
					case 'p': // Parameter space vertices not supported...
						tok.consumeToEOL();
						break;
					}
					break;
				case 'f':
				{
					//face
					// determine the type, and read the initial vertex, all entries in a face must have the same format
					// formats are:
					// 1  #
					// 2  #/#
					// 3  #/#/#
					// 4  #//#
					// we need to 'hand read' the first run, to decode the formatting.
					format = 0;
					if (!tok.getTokenInt(idx[0][0])) {
						assert(0);
						return false;
					}
					// on our way.
					format = 1;
					if (tok.consumeOneDelim()) {
						if (tok.consumeOneDelim()) {
							// automatically format 4.
							format = 4;
						}
						if (!tok.getTokenInt(idx[0][1])) {
							assert(0);
							return false;
						}
						if (format != 4)
						{
							format = 2; // at least format 2.
							tok.setConsumeWS(false);
							if (tok.consumeOneDelim()) {
								if (tok.getTokenInt(idx[0][2])) {
									// automatically format 3
									format = 3;
								}
								// else remain format 2, in case of "#/#/" wacky format.
							}
							tok.setConsumeWS(true);
						}
					}
					switch (format) {
					case 1: // #
					{ //This face has only vertex indices
						//grab the second vertex to prime
						tok.getTokenInt(idx[1][0]);
						while (tok.getTokenInt(idx[2][0])) {
							//add the indices
							vertices.clear();
							for (unsigned char ii = 0; ii < 3; ii++) {
								vertices.push_back(SurfaceMesh::Vertex(idx[ii][0] - 1));
							}
							//prepare for the next iteration
							idx[1][0] = idx[2][0];
						}
						break;
					}

					case 2: // #/#
					{ //This face has vertex and texture coordinate indices

						//grab the second vertex to prime
						tok.getTokenIntArray(idx[1], 2);

						while (tok.getTokenIntArray(idx[2], 2) == 2) {

							//add the indices
							vertices.clear();
							halfedge_tex_idx.clear();
							for (unsigned char ii = 0; ii < 3; ii++) {
								vertices.push_back(SurfaceMesh::Vertex(idx[ii][0] - 1));
								halfedge_tex_idx.push_back(idx[ii][1] - 1);
							}
							//prepare for the next iteration
							idx[1][0] = idx[2][0];
							idx[1][1] = idx[2][1];
						}
						with_tex_coord = true;
						break;
					}


					case 3: // #/#/#
					{ //This face has vertex, texture coordinate, and normal indices

						//grab the second vertex to prime
						tok.getTokenIntArray(idx[1], 3);

						//create the fan
						while (tok.getTokenIntArray(idx[2], 3) == 3) {

							//add the indices
							vertices.clear();
							halfedge_tex_idx.clear();
							for (unsigned char ii = 0; ii < 3; ii++) {
								vertices.push_back(SurfaceMesh::Vertex(idx[ii][0] - 1));
								halfedge_tex_idx.push_back(idx[ii][1] - 1);
								//_nIndex.push_back( idx[ii][2]);
							}

							//prepare for the next iteration
							idx[1][0] = idx[2][0];
							idx[1][1] = idx[2][1];
							idx[1][2] = idx[2][2];
						}

						with_tex_coord = true;
						break;
					}

					case 4: // #//#
					{ //This face has vertex and normal indices

						//grab the second vertex to prime
						tok.getTokenIntArray(idx[1], 2);

						//create the fan
						while (tok.getTokenIntArray(idx[2], 2) == 2) {

							//add the indices
							vertices.clear();
							for (unsigned char ii = 0; ii < 3; ii++) {
								vertices.push_back(SurfaceMesh::Vertex(idx[ii][0] - 1));
							}
							//prepare for the next iteration
							idx[1][0] = idx[2][0];
							idx[1][1] = idx[2][1];
						}

						//hasNormals = true;
						break;
					}
					}

					SurfaceMesh::Face f = mesh->add_face(vertices);
					// add texture coordinates
					if (with_tex_coord)
					{
						if (!tex_coords)   // the first face that has texture coordinates
							tex_coords = mesh->halfedge_property<vec2>("h:texcoord");
						SurfaceMesh::HalfedgeAroundFaceCirculator h_fit = mesh->halfedges(f);
						SurfaceMesh::HalfedgeAroundFaceCirculator h_end = h_fit;
						unsigned v_idx = 0;
						do
						{
							tex_coords[*h_fit] = all_tex_coords.at(halfedge_tex_idx.at(v_idx));
							++v_idx;
							++h_fit;
						} while (h_fit != h_end);
					}

				}
				break;

				case 's':
				case 'g':
				case 'u':
					//all presently ignored
				default:
					tok.consumeToEOL();
				}
			}
			std::cout << "read file done" << std::endl;
			return mesh->n_faces() > 0;
		}
#endif


		//-----------------------------------------------------------------------------


		bool save_obj(const std::string& file_name, const SurfaceMesh* mesh)
		{
			if (!mesh) {
				std::cerr << "null mesh pointer" << std::endl;
				return false;
			}

			FILE* out = fopen(file_name.c_str(), "w");
			if (!out) {
				std::cerr << "count not open file \'" << file_name << "\'" << std::endl;
				return false;
			}

			dvec3 p0(0.0f, 0.0f, 0.0f);
            auto offset = mesh->get_model_property<easy3d::dvec3>("translation");
            if (offset) {
				// Read translation offset.
				// This allows to work with double-precision coordinates.
                p0 = offset[0];
            }

			// comment
            fprintf(out, "# OBJ exported from Easy3D\n");

			//vertices
			SurfaceMesh::VertexProperty<vec3> points = mesh->get_vertex_property<vec3>("v:point");
			for (SurfaceMesh::VertexIterator vit = mesh->vertices_begin(); vit != mesh->vertices_end(); ++vit)
			{
				const vec3& p = points[*vit];
				fprintf(out, "v %.10f %.10f %.10f\n", p[0] + p0[0], p[1] + p0[1], p[2] + p0[2]);
			}
            std::cout << "surface mesh model translated by [" << p0 << "]" << std::endl;

			//normals
			SurfaceMesh::VertexProperty<vec3> normals = mesh->get_vertex_property<vec3>("v:normal");
			if (normals)
			{
				for (SurfaceMesh::VertexIterator vit = mesh->vertices_begin(); vit != mesh->vertices_end(); ++vit)
				{
					const vec3& p = normals[*vit];
					fprintf(out, "vn %.10f %.10f %.10f\n", p[0], p[1], p[2]);
				}
			}

			//optionally texture coordinates
			// do we have them?
			std::vector<std::string> h_props = mesh->halfedge_properties();
			bool with_tex_coord = false;
			std::vector<std::string>::iterator h_prop_end = h_props.end();
			std::vector<std::string>::iterator h_prop_start = h_props.begin();
			while (h_prop_start != h_prop_end)
			{
				if (0 == (*h_prop_start).compare("h:texcoord"))
				{
					with_tex_coord = true;
				}
				++h_prop_start;
			}

			//if so then add
			if (with_tex_coord)
			{
				SurfaceMesh::HalfedgeProperty<vec2> tex_coord = mesh->get_halfedge_property<vec2>("h:texcoord");
				for (SurfaceMesh::HalfedgeIterator hit = mesh->halfedges_begin(); hit != mesh->halfedges_end(); ++hit)
				{
					const vec2& pt = tex_coord[*hit];
					fprintf(out, "vt %.10f %.10f\n", pt[0], pt[1]);
				}
			}

			//faces
			for (SurfaceMesh::FaceIterator fit = mesh->faces_begin(); fit != mesh->faces_end(); ++fit)
			{
				fprintf(out, "f");
				SurfaceMesh::VertexAroundFaceCirculator fvit = mesh->vertices(*fit), fvend = fvit;
				SurfaceMesh::HalfedgeAroundFaceCirculator fhit = mesh->halfedges(*fit);
				do
				{
					if (with_tex_coord)
					{
						// write vertex index, tex_coord index and normal index
						fprintf(out, " %d/%d/%d", (*fvit).idx() + 1, (*fhit).idx() + 1, (*fvit).idx() + 1);
						++fhit;
					}
					else
					{
						// write vertex index
						if (normals) {
							// and normal index if provided
							fprintf(out, " %d//%d", (*fvit).idx() + 1, (*fvit).idx() + 1);
						} else {
							// in case we don't have normals, just
							// construct the faces.
							fprintf(out, " %d", (*fvit).idx() + 1);
						}
					}
				} while (++fvit != fvend);
				fprintf(out, "\n");
			}

			fclose(out);
			return true;
		}


	} // namespace io

} // namespace easy3d

