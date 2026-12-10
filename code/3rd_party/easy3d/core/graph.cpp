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


#include <easy3d/core/graph.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>


namespace easy3d {


    Graph::Graph()
    {
        // allocate standard properties
        // same list is used in operator=() and assign()
        vconn_    = add_vertex_property<VertexConnectivity>("v:connectivity");
        econn_    = add_edge_property<EdgeConnectivity>("e:connectivity");
        vpoint_   = add_vertex_property<vec3>("v:point");
        vdeleted_ = add_vertex_property<bool>("v:deleted", false);
        edeleted_ = add_edge_property<bool>("e:deleted", false);

        mprops_.push_back();

        deleted_vertices_ = deleted_edges_ = 0;
        garbage_ = false;
    }


    //-----------------------------------------------------------------------------


    Graph::~Graph()
    {
    }


    //-----------------------------------------------------------------------------


    Graph& Graph::operator=(const Graph& rhs)
    {
        if (this != &rhs)
        {
            // deep copy of property containers
            vprops_ = rhs.vprops_;
            eprops_ = rhs.eprops_;
            mprops_ = rhs.mprops_;

            // property handles contain pointers, have to be reassigned
            vconn_    = vertex_property<VertexConnectivity>("v:connectivity");
            econn_    = edge_property<EdgeConnectivity>("e:connectivity");
            vdeleted_ = vertex_property<bool>("v:deleted");
            edeleted_ = edge_property<bool>("e:deleted");
            vpoint_   = vertex_property<vec3>("v:point");

            // how many elements are deleted?
            deleted_vertices_ = rhs.deleted_vertices_;
            deleted_edges_    = rhs.deleted_edges_;
            garbage_          = rhs.garbage_;
        }

        return *this;
    }


    //-----------------------------------------------------------------------------


    Graph& Graph::assign(const Graph& rhs)
    {
        if (this != &rhs)
        {
            // clear properties
            vprops_.clear();
            eprops_.clear();
            mprops_.clear();

            // allocate standard properties
            vconn_    = add_vertex_property<VertexConnectivity>("v:connectivity");
            econn_    = add_edge_property<EdgeConnectivity>("e:connectivity");
            vpoint_   = add_vertex_property<vec3>("v:point");
            vdeleted_ = add_vertex_property<bool>("v:deleted", false);
            edeleted_ = add_edge_property<bool>("e:deleted", false);

            // copy properties from other mesh
            vconn_.array()     = rhs.vconn_.array();
            econn_.array()     = rhs.econn_.array();
            vpoint_.array()    = rhs.vpoint_.array();
            vdeleted_.array()  = rhs.vdeleted_.array();
            edeleted_.array()  = rhs.edeleted_.array();

            // resize (needed by property containers)
            vprops_.resize(rhs.vertices_size());
            eprops_.resize(rhs.edges_size());
            mprops_.resize(1);

            // how many elements are deleted?
            deleted_vertices_ = rhs.deleted_vertices_;
            deleted_edges_    = rhs.deleted_edges_;
            garbage_          = rhs.garbage_;
        }

        return *this;
    }


    //-----------------------------------------------------------------------------


    void Graph::clear()
    {
        vprops_.resize(0);
        eprops_.resize(0);
        mprops_.resize(0);

        free_memory();

        // A graph owns exactly one model-property slot (see the constructor), which
        // was removed by the resize above. Restore it so that model properties can
        // still be accessed/added on the cleared graph.
        mprops_.resize(1);

        deleted_vertices_ = deleted_edges_ = 0;
        garbage_ = false;
    }


    //-----------------------------------------------------------------------------


    void Graph::free_memory()
    {
        vprops_.free_memory();
        eprops_.free_memory();
        mprops_.free_memory();
    }


    //-----------------------------------------------------------------------------


    void Graph::reserve(unsigned int nvertices, unsigned int nedges)
    {
        vprops_.reserve(nvertices);
        eprops_.reserve(nedges);
        mprops_.reserve(1);
    }


    //-----------------------------------------------------------------------------


    void Graph::property_stats() const
    {
        std::vector<std::string> props;

        std::cout << "vertex properties:\n";
        props = vertex_properties();
        for (unsigned int i=0; i<props.size(); ++i)
            std::cout << "\t" << props[i] << std::endl;

        std::cout << "edge properties:\n";
        props = edge_properties();
        for (unsigned int i=0; i<props.size(); ++i)
            std::cout << "\t" << props[i] << std::endl;

        std::cout << "model properties:\n";
        props = model_properties();
        for (unsigned int i = 0; i < props.size(); ++i)
            std::cout << "\t" << props[i] << std::endl;
    }


    //-----------------------------------------------------------------------------


    Graph::Vertex Graph:: add_vertex(const vec3& p)
    {
        Vertex v = new_vertex();
        vpoint_[v] = p;
        return v;
    }


    Graph::Edge Graph::add_edge(const Vertex& start, const Vertex& end) {
        if (!is_valid(start) || !is_valid(end) || is_deleted(start) || is_deleted(end)) {
            std::cerr << "[Graph] cannot connect an invalid or deleted vertex ["
                      << start << ", " << end << "]" << std::endl;
            return Edge();
        }

        // A self-loop cannot be represented: the circulators and find_edge() assume
        // that the two endpoints of an edge are different vertices.
        if (start == end) {
            std::cerr << "[Graph] cannot add a self-loop on vertex [" << start << "]" << std::endl;
            return Edge();
        }

        // Keep the graph simple: an edge is uniquely identified by its endpoints.
        Edge e = find_edge(start, end);
        if (e.is_valid())
            return e;

        e = new_edge();
        econn_[e].source_ = start;
        econn_[e].target_ = end;
        vconn_[start].edges_.push_back(e);
        vconn_[end].edges_.push_back(e);
        return e;
    }


    //-----------------------------------------------------------------------------


    Graph::Edge Graph::find_edge(Vertex start, Vertex end) const
    {
        if (!is_valid(start) || !is_valid(end))
            return Edge();

        for (auto e : edges(start)) {
            if (from_vertex(e) == end || to_vertex(e) == end)
                return e;
        }

        return Edge();
    }


    //-----------------------------------------------------------------------------


    unsigned int Graph::valence(Vertex v) const
    {
        return static_cast<unsigned int>(vconn_[v].edges_.size());
    }


    //-----------------------------------------------------------------------------

    float Graph::edge_length(Edge e) const
    {
        return norm(vpoint_[from_vertex(e)] - vpoint_[to_vertex(e)]);
    }


    //-----------------------------------------------------------------------------

    void Graph::delete_vertex(Vertex v)
    {
        if (!is_valid(v) || vdeleted_[v])
            return;

        // The incident edges cannot survive their vertex. Copy the adjacency list
        // first, because delete_edge() modifies it while we iterate.
        const std::vector<Edge> incident_edges = vconn_[v].edges_;
        for (auto e : incident_edges)
            delete_edge(e);

        vdeleted_[v] = true;
        deleted_vertices_++;
        garbage_ = true;
    }


    //-----------------------------------------------------------------------------


    void Graph::delete_edge(Edge e)
    {
        if (!is_valid(e) || edeleted_[e])
            return;

        // Unlink the edge from the adjacency lists of its endpoints. The graph
        // circulators iterate these lists directly and do not skip deleted edges,
        // so the edge must be removed from them immediately.
        for (unsigned int i = 0; i < 2; ++i) {
            const Vertex v = (i == 0) ? from_vertex(e) : to_vertex(e);
            std::vector<Edge>& incident_edges = vconn_[v].edges_;
            incident_edges.erase(std::remove(incident_edges.begin(), incident_edges.end(), e),
                                 incident_edges.end());
        }

        edeleted_[e] = true;
        deleted_edges_++;
        garbage_ = true;
    }


    //-----------------------------------------------------------------------------

    void Graph::garbage_collection()
    {
        if (!garbage_)
            return;

        const int nV = static_cast<int>(vertices_size());
        const int nE = static_cast<int>(edges_size());

        // Set up handle mappings. Because the maps are ordinary properties, swapping
        // two elements of the property containers also swaps their mapping entries;
        // since the compaction is a sequence of transpositions, vmap/emap end up
        // mapping an old index to the new (compacted) index.
        VertexProperty<Vertex> vmap = add_vertex_property<Vertex>("v:garbage-collection");
        EdgeProperty<Edge>     emap = add_edge_property<Edge>("e:garbage-collection");
        for (int i = 0; i < nV; ++i)
            vmap[Vertex(i)] = Vertex(i);
        for (int i = 0; i < nE; ++i)
            emap[Edge(i)] = Edge(i);

        // Compact deleted vertices towards the end.
        int new_nv = nV;
        if (nV > 0)
        {
            int i0 = 0;
            int i1 = nV - 1;

            while (true)
            {
                // find first deleted and last un-deleted
                while (!vdeleted_[Vertex(i0)] && i0 < i1)  ++i0;
                while ( vdeleted_[Vertex(i1)] && i0 < i1)  --i1;
                if (i0 >= i1) break;

                // swap
                vprops_.swap(i0, i1);
            };

            // remember new size
            new_nv = vdeleted_[Vertex(i0)] ? i0 : i0 + 1;
        }

        // Compact deleted edges towards the end.
        int new_ne = nE;
        if (nE > 0)
        {
            int i0 = 0;
            int i1 = nE - 1;

            while (true)
            {
                // find first deleted and last un-deleted
                while (!edeleted_[Edge(i0)] && i0 < i1)  ++i0;
                while ( edeleted_[Edge(i1)] && i0 < i1)  --i1;
                if (i0 >= i1) break;

                // swap
                eprops_.swap(i0, i1);
            };

            // remember new size
            new_ne = edeleted_[Edge(i0)] ? i0 : i0 + 1;
        }

        // The connectivity stores handles, so remap it to the compacted indices.
        for (int i = 0; i < new_ne; ++i) {
            EdgeConnectivity& conn = econn_[Edge(i)];
            conn.source_ = vmap[conn.source_];
            conn.target_ = vmap[conn.target_];
        }
        for (int i = 0; i < new_nv; ++i) {
            for (auto& e : vconn_[Vertex(i)].edges_)
                e = emap[e];
        }

        // remove handle maps
        remove_vertex_property(vmap);
        remove_edge_property(emap);

        // finally resize arrays
        vprops_.resize(new_nv);
        eprops_.resize(new_ne);
        vprops_.free_memory();
        eprops_.free_memory();

        deleted_vertices_ = deleted_edges_ = 0;
        garbage_ = false;
    }


//    std::vector<Graph::Vertex> Graph::vertices(Vertex v) const {
//        assert(v.is_valid());
//        std::vector<Graph::Vertex> result;
//        for (auto e : edges(v)) {
//            Vertex another = from_vertex(e);
//            if (another != v)
//                result.push_back(another);
//            else
//                result.push_back(to_vertex(e));
//        }

//        return result;
//    }


} // namespace easy3d
