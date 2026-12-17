#!/usr/bin/env python3
"""Build and independently validate full-network GraphML/GEXF downloads."""

import gzip
import json
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

BASE = Path("../PlasmidSurfer/exports/full_network_v1/downloads_v1")
PREFIX = "PlasmidSurfer_FullReduced_72556"
SOURCE = BASE / f"{PREFIX}_network.json.gz"

NODE_FIELDS = [
    ("accession", "string"),
    ("species", "string"),
    ("length_bp", "integer"),
    ("source_pling_relationship_count", "integer"),
    ("connected_component_id", "integer"),
    ("predicted_mobility", "string"),
    ("replicons", "string"),
    ("relaxase_types", "string"),
    ("mpf_type", "string"),
    ("orit_types", "string"),
    ("amrfinder_record_count", "integer"),
    ("integron_element_count", "integer"),
    ("isescan_feature_count", "integer"),
    ("ta_distinct_loci", "integer"),
]

EDGE_FIELDS = [
    ("dcj_distance", "integer"),
    ("is_spanning_forest_edge", "integer"),
]


def xml_text(value):
    return escape(str(value))


def xml_attr(value):
    return quoteattr(str(value))


def expected_fields(record, fields):
    return {
        name: str(record[name]).lower()
        if isinstance(record[name], bool)
        else str(record[name])
        for name, _ in fields
        if record.get(name) is not None
    }


def write_graphml(path, data):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as out:
        def write(line):
            out.write(line + "\n")

        write('<?xml version="1.0" encoding="UTF-8"?>')
        write('<graphml xmlns="http://graphml.graphdrawing.org/xmlns">')

        write(
            '<key id="g_provenance" for="graph" '
            'attr.name="provenance_json" attr.type="string"/>'
        )

        for name, datatype in NODE_FIELDS:
            graph_type = "int" if datatype == "integer" else datatype

            write(
                f'<key id="n_{name}" for="node" '
                f'attr.name="{name}" attr.type="{graph_type}"/>'
            )

        for name, datatype in EDGE_FIELDS:
            write(
                f'<key id="e_{name}" for="edge" '
                f'attr.name="{name}" attr.type="int"/>'
            )

        write('<graph id="PLING" edgedefault="undirected">')

        write(
            '<data key="g_provenance">'
            + xml_text(json.dumps(data["metadata"], ensure_ascii=False))
            + '</data>'
        )

        for node in data["nodes"]:
            write(f'<node id={xml_attr(node["accession"])}>')

            for name, _ in NODE_FIELDS:
                value = node.get(name)

                if value is not None:
                    write(
                        f'<data key="n_{name}">'
                        f'{xml_text(value)}</data>'
                    )

            write('</node>')

        for index, edge in enumerate(data["edges"], 1):
            write(
                f'<edge id="e{index}" '
                f'source={xml_attr(edge["source"])} '
                f'target={xml_attr(edge["target"])}>'
            )

            for name, _ in EDGE_FIELDS:
                write(
                    f'<data key="e_{name}">'
                    f'{xml_text(edge[name])}</data>'
                )

            write('</edge>')

        write('</graph>')
        write('</graphml>')


def write_gexf(path, data):
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as out:
        def write(line):
            out.write(line + "\n")

        write('<?xml version="1.0" encoding="UTF-8"?>')
        write(
            '<gexf xmlns="http://www.gexf.net/1.2draft" '
            'version="1.2">'
        )

        date = data["metadata"]["generated_utc"][:10]

        write(f'<meta lastmodifieddate={xml_attr(date)}>')
        write('<creator>PlasmidSurfer</creator>')
        write(
            '<description>'
            + xml_text(json.dumps(data["metadata"], ensure_ascii=False))
            + '</description>'
        )
        write('</meta>')

        write('<graph mode="static" defaultedgetype="undirected">')

        write('<attributes class="node">')

        for index, (name, datatype) in enumerate(NODE_FIELDS):
            write(
                f'<attribute id="n{index}" '
                f'title={xml_attr(name)} type={xml_attr(datatype)}/>'
            )

        write('</attributes>')
        write('<attributes class="edge">')

        for index, (name, datatype) in enumerate(EDGE_FIELDS):
            write(
                f'<attribute id="e{index}" '
                f'title={xml_attr(name)} type={xml_attr(datatype)}/>'
            )

        write('</attributes>')

        write('<nodes>')

        for node in data["nodes"]:
            accession = xml_attr(node["accession"])

            write(f'<node id={accession} label={accession}>')
            write('<attvalues>')

            for index, (name, _) in enumerate(NODE_FIELDS):
                value = node.get(name)

                if value is not None:
                    write(
                        f'<attvalue for="n{index}" '
                        f'value={xml_attr(value)}/>'
                    )

            write('</attvalues>')
            write('</node>')

        write('</nodes>')
        write('<edges>')

        for index, edge in enumerate(data["edges"], 1):
            write(
                f'<edge id="{index}" '
                f'source={xml_attr(edge["source"])} '
                f'target={xml_attr(edge["target"])}>'
            )

            write('<attvalues>')

            for position, (name, _) in enumerate(EDGE_FIELDS):
                write(
                    f'<attvalue for="e{position}" '
                    f'value={xml_attr(edge[name])}/>'
                )

            write('</attvalues>')
            write('</edge>')

        write('</edges>')
        write('</graph>')
        write('</gexf>')


def validate_xml(path, kind, data):
    """Parse the entire generated XML and compare every record."""

    node_count = 0
    edge_count = 0
    provenance_found = False

    with gzip.open(path, "rb") as handle:
        context = ET.iterparse(handle, events=("end",))

        for _, element in context:
            tag = element.tag.rsplit("}", 1)[-1]

            if (
                kind == "graphml"
                and tag == "data"
                and element.attrib.get("key") == "g_provenance"
            ):
                assert json.loads(element.text) == data["metadata"]
                provenance_found = True

            if kind == "gexf" and tag == "description":
                assert json.loads(element.text) == data["metadata"]
                provenance_found = True

            if tag == "node":
                assert node_count < len(data["nodes"])

                reference = data["nodes"][node_count]
                assert element.attrib["id"] == reference["accession"]

                if kind == "graphml":
                    observed = {
                        child.attrib["key"][2:]: child.text or ""
                        for child in element
                        if child.tag.rsplit("}", 1)[-1] == "data"
                    }
                else:
                    observed = {
                        NODE_FIELDS[int(child.attrib["for"][1:])][0]:
                            child.attrib["value"]
                        for group in element
                        for child in group
                        if child.tag.rsplit("}", 1)[-1] == "attvalue"
                    }

                assert observed == expected_fields(reference, NODE_FIELDS), (
                    f"Node attribute mismatch: {reference['accession']}"
                )

                node_count += 1
                element.clear()

            elif tag == "edge":
                assert edge_count < len(data["edges"])

                reference = data["edges"][edge_count]

                assert element.attrib["source"] == reference["source"]
                assert element.attrib["target"] == reference["target"]

                if kind == "graphml":
                    observed = {
                        child.attrib["key"][2:]: child.text or ""
                        for child in element
                        if child.tag.rsplit("}", 1)[-1] == "data"
                    }
                else:
                    observed = {
                        EDGE_FIELDS[int(child.attrib["for"][1:])][0]:
                            child.attrib["value"]
                        for group in element
                        for child in group
                        if child.tag.rsplit("}", 1)[-1] == "attvalue"
                    }

                assert observed == expected_fields(reference, EDGE_FIELDS), (
                    f"Edge attribute mismatch at record {edge_count + 1}"
                )

                edge_count += 1
                element.clear()

    assert provenance_found, "Dataset provenance missing"
    assert node_count == len(data["nodes"])
    assert edge_count == len(data["edges"])

    print(
        f"PASS: {kind.upper()} — "
        f"{node_count:,} nodes, {edge_count:,} edges, "
        "all attributes and provenance match",
        flush=True
    )


def main():
    print("=== FULL PLASMIDSURFER GRAPHML/GEXF EXPORT ===", flush=True)

    assert SOURCE.is_file(), f"Missing validated network: {SOURCE}"

    with gzip.open(SOURCE, "rt", encoding="utf-8") as handle:
        data = json.load(handle)

    assert len(data["nodes"]) == 72556
    assert len(data["edges"]) == 277086
    assert data["metadata"]["dataset"] == "PLSDB_2024_05_31_v2"
    assert (
        data["metadata"]["export_scope"]
        == "complete_reduced_visualization_network"
    )

    assert data["metadata"]["node_columns"] == [
        name for name, _ in NODE_FIELDS
    ]
    assert data["metadata"]["edge_columns"] == [
        "source", "target", "dcj_distance",
        "is_spanning_forest_edge"
    ]

    destinations = {
        "graphml": BASE / f"{PREFIX}.graphml.gz",
        "gexf": BASE / f"{PREFIX}.gexf.gz",
    }

    for path in destinations.values():
        assert not path.exists(), f"Refusing overwrite: {path}"

    print("PASS: Validated source network loaded", flush=True)

    with tempfile.TemporaryDirectory(
        dir=BASE, prefix=".xml_export_staging_"
    ) as directory:
        staging = Path(directory)

        graphml = staging / destinations["graphml"].name
        gexf = staging / destinations["gexf"].name

        write_graphml(graphml, data)
        print("PASS: GraphML generated", flush=True)

        write_gexf(gexf, data)
        print("PASS: GEXF generated", flush=True)

        validate_xml(graphml, "graphml", data)
        validate_xml(gexf, "gexf", data)

        assert not any(path.exists() for path in destinations.values())

        graphml.rename(destinations["graphml"])
        gexf.rename(destinations["gexf"])

    print("\n=== GENERATED SCIENTIFIC DOWNLOADS ===")

    for path in destinations.values():
        print(f"{path.name}: {path.stat().st_size / 1048576:.2f} MiB")

    print("\n============================================")
    print("VALIDATION: PASS")
    print("Plasmids: 72,556")
    print("Reduced PLING relationships: 277,086")
    print("Original PLING relationships: 14,440,468")
    print("GraphML and GEXF: Independently parsed and validated")
    print("Scientific attributes and DCJ distances: PRESERVED")
    print("Output:", BASE.resolve())
    print("Original datasets: UNCHANGED")
    print("Website: UNCHANGED")
    print("Vercel production: UNCHANGED")
    print("============================================")


if __name__ == "__main__":
    main()
