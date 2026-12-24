use serde_json::{Value, from_value, json, to_value};
use vrs::{
    deref,
    enderef::{EnderefError, ObjectStore, StoredObject},
    enref, enref_with_id, ga4gh_identify,
    models::*,
};

fn allele(location: Value) -> Value {
    json!({"type":"Allele","location":location,"state":{"type":"LiteralSequenceExpression","sequence":"T"}})
}

#[test]
fn python_alleles_preserve_annotations_and_compute_keys() {
    // vrs-python tests/test_vrs.py test_enref and test_enref2
    for (start, accession, loc_digest, annotation, computed) in [
        (
            128325834,
            "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
            "TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
            "SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
            "SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
        ),
        (
            44908821,
            "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl",
            "wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz",
            "LDzK5JahEZG2Ua_5itDtVV8v3O1ptTgI",
            "0AePZIWZUNsUlQTamyLrjm2HWUw2opLt",
        ),
    ] {
        let loc_id = format!("ga4gh:SL.{loc_digest}");
        let loc = json!({"type":"SequenceLocation","start":start,"end":start+1,"sequenceReference":{"type":"SequenceReference","refgetAccession":accession},"id":loc_id,"digest":loc_digest});
        let mut expected = allele(loc.clone());
        expected["digest"] = json!(annotation);
        expected["id"] = json!(format!("ga4gh:VA.{annotation}"));
        let original: Allele = from_value(expected.clone()).unwrap();
        let mut store = ObjectStore::new();
        let (id, result) = enref_with_id(&original, Some(&mut store)).unwrap();
        assert_eq!(id, format!("ga4gh:VA.{computed}"));
        assert_eq!(to_value(&original).unwrap(), expected);
        expected["location"] = json!(loc_id);
        assert_eq!(to_value(&result).unwrap(), expected);
        assert_eq!(store.len(), 2);
        assert_eq!(
            store[&id],
            StoredObject::Variation(Variation::Allele(Box::new(result.clone())))
        );
        assert_eq!(
            store[&loc_id],
            StoredObject::Location(from_value(loc).unwrap())
        );
        assert_eq!(enref(&original, None).unwrap(), result);
        assert_eq!(deref(&result, &store).unwrap(), original);
    }
}

#[test]
fn nested_block_and_mixed_references() {
    let a = allele(json!({"type":"SequenceLocation","start":1,"end":2}));
    let mut b = a.clone();
    b["state"]["sequence"] = json!("A");
    let block = json!({"type":"CisPhasedBlock","members":[b,a]});
    let input: Variation =
        from_value(json!({"type":"DerivativeMolecule","components":[block,a,"#local"]})).unwrap();
    let mut store = ObjectStore::new();
    let result = enref(&input, Some(&mut store)).unwrap();
    assert_eq!(store.len(), 5); // molecule, block, two alleles and one shared location
    assert_eq!(ga4gh_identify(&input), ga4gh_identify(&result));
    assert_eq!(enref(&result, None).unwrap(), result);
    let snapshot = store.clone();
    assert_eq!(deref(&result, &store).unwrap(), input);
    assert_eq!(deref(&input, &store).unwrap(), input);
    let mut mixed = to_value(&result).unwrap();
    let block_id = mixed["components"][0].as_str().unwrap();
    let StoredObject::Variation(stored) = &store[block_id] else {
        panic!()
    };
    let mut partial = to_value(stored).unwrap();
    assert_eq!(partial["members"][1], mixed["components"][1]);
    partial["members"][0] = b;
    mixed["components"][0] = partial;
    assert_eq!(
        deref(&from_value::<Variation>(mixed).unwrap(), &store).unwrap(),
        input
    );
    assert_eq!(store, snapshot);
}

#[test]
fn traversal_and_adjacency_stay_inline() {
    let location = json!({"type":"RelativeSequenceLocation","baseSequenceLocation":{"type":"SequenceLocation","start":2},
        "mappedSequenceLocation":{"type":"SequenceOffsetLocation","anchor":3,"anchorOrientation":"right","sequenceReference":"#ref"}});
    let input:DerivativeMolecule=from_value(json!({"type":"DerivativeMolecule","components":[
        {"type":"TraversalBlock","component":{"type":"Adjacency","adjoinedSequences":[location,{"type":"SequenceLocation","end":2}]}},
        {"type":"Terminus","location":location}]})).unwrap();
    let mut store = ObjectStore::new();
    let result = enref(&input, Some(&mut store)).unwrap();
    let value = to_value(&result).unwrap();
    let endpoint = &value["components"][0]["component"]["adjoinedSequences"][0];
    assert!(endpoint["baseSequenceLocation"].is_string());
    assert_eq!(
        endpoint["mappedSequenceLocation"],
        location["mappedSequenceLocation"]
    );
    assert_eq!(ga4gh_identify(&input), ga4gh_identify(&result));
    assert_eq!(deref(&result, &store).unwrap(), input);
}

#[test]
fn reference_errors_and_external_iris() {
    let make = |id: &str| from_value::<Allele>(allele(json!(id))).unwrap();
    let mut store = ObjectStore::new();
    let external = make("example:loc");
    assert_eq!(deref(&external, &store).unwrap(), external);
    assert_eq!(enref(&external, None).unwrap(), external);
    let invalid = make("ga4gh:SL.bad");
    assert!(matches!(
        enref(&invalid, None),
        Err(EnderefError::InvalidIdentifier(_))
    ));
    assert!(matches!(
        deref(&invalid, &store),
        Err(EnderefError::InvalidIdentifier(_))
    ));
    let id = "ga4gh:SL.TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe";
    let input = make(id);
    assert_eq!(
        deref(&input, &store),
        Err(EnderefError::MissingReference(id.into()))
    );
    store.insert(
        id.into(),
        StoredObject::Variation(Variation::Allele(Box::new(external))),
    );
    assert_eq!(
        deref(&input, &store),
        Err(EnderefError::IncompatibleType(id.into()))
    );
}
