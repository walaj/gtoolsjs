const resultRoot = document.querySelector('#result-root');
const statusPill = document.querySelector('#status-pill');
const xrefTemplate = document.querySelector('#xref-template');

const forms = {
  gene: document.querySelector('#gene-form'),
  variant: document.querySelector('#variant-form'),
  map: document.querySelector('#map-form'),
};
const geneCuratedOnlyInput = forms.gene.querySelector('[name="curated_only"]');
const predictedPrefixes = ['XM_', 'XR_', 'XP_', 'YP_', 'WP_', 'ZP_'];
let lastGenePayload = null;

const setStatus = (label, mode) => {
  statusPill.textContent = label;
  statusPill.className = `status-pill ${mode}`;
};

const setLoading = (label) => {
  setStatus(label, 'loading');
  resultRoot.innerHTML = `
    <div class="loading-panel">
      <div class="loading-bar"></div>
      <div class="loading-bar"></div>
      <div class="loading-bar"></div>
    </div>
  `;
};

const renderError = (error, detail = '') => {
  setStatus('Error', 'error');
  resultRoot.innerHTML = `
    <div class="error-state">
      <div>
        <p><strong>${escapeHtml(error)}</strong></p>
        ${detail ? `<p>${escapeHtml(detail)}</p>` : ''}
      </div>
    </div>
  `;
};

const fetchJson = async (url) => {
  const response = await fetch(url);
  const data = await response.json();
  if (!response.ok || data.ok === false) {
    throw new Error(data.detail || data.error || `Request failed with ${response.status}`);
  }
  return data;
};

const escapeHtml = (value) => String(value ?? '')
  .replaceAll('&', '&amp;')
  .replaceAll('<', '&lt;')
  .replaceAll('>', '&gt;')
  .replaceAll('"', '&quot;')
  .replaceAll("'", '&#39;');

const buildQuery = (form) => new URLSearchParams(new FormData(form)).toString();

const xrefChip = (item) => {
  const templateNode = xrefTemplate.content.firstElementChild.cloneNode(true);
  const node = item.link ? document.createElement('a') : templateNode;
  node.className = templateNode.className;
  if (item.link) {
    node.href = item.link;
    node.target = '_blank';
    node.rel = 'noreferrer';
  }
  node.classList.toggle('is-canonical', Boolean(item.is_canonical));
  const canonicalFlag = item.is_canonical ? ' canonical' : '';
  node.textContent = `${item.accession}${canonicalFlag}`;
  node.title = [
    item.source,
    item.description,
    item.transcript_ids?.length ? `Transcripts: ${item.transcript_ids.join(', ')}` : '',
  ].filter(Boolean).join(' | ');
  return node.outerHTML;
};

const linkedItems = (items = []) => {
  if (!items.length) {
    return '—';
  }
  return items.map((item) => {
    const label = `${item.display_id || item.accession}${item.source ? ` (${item.source})` : ''}`;
    if (item.link) {
      return `<a href="${escapeHtml(item.link)}" target="_blank" rel="noreferrer">${escapeHtml(label)}</a>`;
    }
    return `<span>${escapeHtml(label)}</span>`;
  }).join('<br>');
};

const isCuratedXref = (item) => {
  const accession = item.accession || item.display_id || '';
  const source = (item.source || '').toLowerCase();
  if (predictedPrefixes.some((prefix) => accession.startsWith(prefix))) {
    return false;
  }
  if (source.includes('sptrembl')) {
    return false;
  }
  return true;
};

const maybeFilterXrefs = (items = []) => (
  geneCuratedOnlyInput.checked ? items.filter(isCuratedXref) : items
);

const renderGene = (payload) => {
  lastGenePayload = payload;
  const gene = payload.gene;
  const xrefs = {
    ...payload.cross_references,
    uniprot: maybeFilterXrefs(payload.cross_references.uniprot || []),
    refseq_transcripts: maybeFilterXrefs(payload.cross_references.refseq_transcripts || []),
    refseq_proteins: maybeFilterXrefs(payload.cross_references.refseq_proteins || []),
    preferred_uniprot: maybeFilterXrefs(payload.cross_references.preferred_uniprot ? [payload.cross_references.preferred_uniprot] : [])[0] || null,
    canonical_transcript_uniprot: maybeFilterXrefs(payload.cross_references.canonical_transcript_uniprot ? [payload.cross_references.canonical_transcript_uniprot] : [])[0] || null,
  };
  const transcripts = payload.transcripts.map((transcript) => (
    transcript.xref_summary ? {
      ...transcript,
      xref_summary: {
        refseq_transcripts: maybeFilterXrefs(transcript.xref_summary.refseq_transcripts || []),
        refseq_proteins: maybeFilterXrefs(transcript.xref_summary.refseq_proteins || []),
        uniprot: maybeFilterXrefs(transcript.xref_summary.uniprot || []),
      },
    } : transcript
  ));

  const xrefGroup = (title, items, fallback) => `
    <div class="xref-group">
      <h4>${escapeHtml(title)}</h4>
      <div class="xref-list">
        ${items.length ? items.map(xrefChip).join('') : `<span class="result-meta">${escapeHtml(fallback)}</span>`}
      </div>
    </div>
  `;

  const transcriptCards = transcripts.map((transcript) => `
    <article class="transcript-card">
      <div class="transcript-head">
        <div class="transcript-row">
          <div>
            <div class="transcript-name">${escapeHtml(transcript.display_id)}</div>
            <div class="result-meta">${escapeHtml(transcript.name)} | ${escapeHtml(transcript.biotype)}</div>
          </div>
          <div class="xref-list">
            ${transcript.is_canonical ? '<span class="badge">Canonical</span>' : ''}
            ${transcript.mane_select ? '<span class="badge teal">MANE-linked</span>' : ''}
            ${transcript.translation_id ? `<span class="coord-chip">${escapeHtml(transcript.translation_id)}</span>` : ''}
          </div>
        </div>
        <div class="metric-grid">
          <div class="metric"><span>Genomic span</span><strong>${escapeHtml(transcript.genomic_coordinates)}</strong></div>
          <div class="metric"><span>Exons</span><strong>${escapeHtml(transcript.exon_count)}</strong></div>
          <div class="metric"><span>cDNA length</span><strong>${escapeHtml(transcript.cdna_length || '—')}</strong></div>
          <div class="metric"><span>Protein length</span><strong>${escapeHtml(transcript.translation_length || '—')}</strong></div>
        </div>
      </div>
      <div class="transcript-body table-wrap">
        <table class="exon-table">
          <thead>
            <tr>
              <th>Exon</th>
              <th>Genomic</th>
              <th>cDNA span</th>
              <th>Length</th>
            </tr>
          </thead>
          <tbody>
            ${transcript.exons.map((exon) => `
              <tr>
                <td>${escapeHtml(exon.number)}</td>
                <td>${escapeHtml(exon.genomic_coordinates)}</td>
                <td>${escapeHtml(exon.cdna_coordinates || '—')}</td>
                <td>${escapeHtml(exon.length || '—')}</td>
              </tr>
            `).join('')}
          </tbody>
        </table>
      </div>
    </article>
  `).join('');

  const mappingRows = transcripts
    .filter((transcript) => transcript.xref_summary && (
      transcript.xref_summary.refseq_transcripts.length ||
      transcript.xref_summary.refseq_proteins.length ||
      transcript.xref_summary.uniprot.length
    ))
    .map((transcript) => `
      <tr>
        <td>${escapeHtml(transcript.display_id)}</td>
        <td>${escapeHtml(transcript.translation_id || '—')}</td>
        <td>${transcript.is_canonical ? '<span class="badge">Canonical</span>' : (transcript.mane_select ? '<span class="badge teal">MANE-linked</span>' : '—')}</td>
        <td>${linkedItems(transcript.xref_summary?.refseq_transcripts || [])}</td>
        <td>${linkedItems(transcript.xref_summary?.refseq_proteins || [])}</td>
        <td>${linkedItems(transcript.xref_summary?.uniprot || [])}</td>
      </tr>
    `).join('');

  resultRoot.innerHTML = `
    <div class="result-stack">
      <section class="result-card">
        <header>
          <div>
            <p class="kicker">${escapeHtml(gene.assembly_name)}</p>
            <h3>${escapeHtml(gene.symbol)}</h3>
            <p>${escapeHtml(gene.description || 'No description returned.')}</p>
          </div>
          <div class="xref-list">
            ${gene.biotype ? `<span class="badge teal">${escapeHtml(gene.biotype)}</span>` : ''}
            ${gene.coordinates ? `<span class="coord-chip">${escapeHtml(gene.coordinates)}</span>` : ''}
          </div>
        </header>
        <div class="hero-grid">
          <div class="metric"><span>Canonical transcript</span><strong>${escapeHtml(gene.canonical_transcript_id || '—')}</strong></div>
          <div class="metric"><span>Canonical protein</span><strong>${escapeHtml(gene.canonical_protein_id || '—')}</strong></div>
          <div class="metric"><span>Total transcripts</span><strong>${escapeHtml(transcripts.length)}</strong></div>
          <div class="metric"><span>Gene ID</span><strong>${escapeHtml(gene.id || '—')}</strong></div>
        </div>
      </section>

      <section class="result-card">
        <header>
          <div>
            <p class="kicker">Cross-references</p>
            <h3>Transcript to RefSeq / UniProt mapping</h3>
          </div>
          <div class="result-meta">Scope ${escapeHtml(xrefs.scope || '—')} | ${escapeHtml(xrefs.transcripts_covered || 0)} transcripts enriched${geneCuratedOnlyInput.checked ? ' | curated only' : ''}</div>
        </header>
        <div class="callout">
          <strong>Preferred UniProt:</strong>
          ${xrefs.preferred_uniprot ? `<a href="${escapeHtml(xrefs.preferred_uniprot.link)}" target="_blank" rel="noreferrer">${escapeHtml(xrefs.preferred_uniprot.display_id || xrefs.preferred_uniprot.accession)}</a>` : '—'}
          ${xrefs.preferred_uniprot ? `| ${escapeHtml(xrefs.preferred_uniprot.source)}` : ''}
          <br>
          <strong>Canonical transcript-linked UniProt:</strong>
          ${xrefs.canonical_transcript_uniprot ? `<a href="${escapeHtml(xrefs.canonical_transcript_uniprot.link)}" target="_blank" rel="noreferrer">${escapeHtml(xrefs.canonical_transcript_uniprot.display_id || xrefs.canonical_transcript_uniprot.accession)}</a>` : '—'}
          ${xrefs.canonical_transcript_uniprot ? `| ${escapeHtml(xrefs.canonical_transcript_uniprot.source)}` : ''}
        </div>
        ${xrefs.preferred_uniprot && xrefs.uniprot_summary ? `
          <div class="callout">
            <strong>Preferred UniProt summary:</strong>
            <a href="${escapeHtml(xrefs.uniprot_summary.link)}" target="_blank" rel="noreferrer">${escapeHtml(xrefs.uniprot_summary.accession)}</a>
            | ${escapeHtml(xrefs.uniprot_summary.entry_id || '—')}
            | ${escapeHtml(xrefs.uniprot_summary.protein_name || '—')}
            | ${escapeHtml(xrefs.uniprot_summary.sequence_length || '—')} aa
            | ${escapeHtml(xrefs.uniprot_summary.entry_type || '—')}
          </div>
        ` : ''}
        <div class="table-wrap">
          <table class="mapping-table">
            <thead>
              <tr>
                <th>Ensembl transcript</th>
                <th>Ensembl protein</th>
                <th>Flag</th>
                <th>RefSeq transcript(s)</th>
                <th>RefSeq protein(s)</th>
                <th>UniProt</th>
              </tr>
            </thead>
            <tbody>
              ${mappingRows || '<tr><td colspan="6">No transcript-level external mappings loaded.</td></tr>'}
            </tbody>
          </table>
        </div>
        <div class="xref-grid">
          ${xrefGroup('UniProt IDs', xrefs.uniprot || [], 'No UniProt IDs returned.')}
          ${xrefGroup('RefSeq transcripts', xrefs.refseq_transcripts || [], 'No RefSeq transcripts returned.')}
          ${xrefGroup('RefSeq proteins', xrefs.refseq_proteins || [], 'No RefSeq proteins returned.')}
        </div>
      </section>

      <section class="result-card">
        <header>
          <div>
            <p class="kicker">Transcript panel</p>
            <h3>Transcript and exon coordinates</h3>
          </div>
          <div class="result-meta">Canonical and MANE-linked entries float to the top.</div>
        </header>
        <div class="transcript-list">
          ${transcriptCards || '<div class="result-meta">No transcripts returned.</div>'}
        </div>
      </section>
    </div>
  `;
  setStatus('Gene ready', 'success');
};

const renderVariant = (payload) => {
  const genomic = payload.genomic_match;
  const alt = payload.alternate_build;
  const rows = payload.transcript_matches.map((item) => `
    <tr>
      <td>${escapeHtml(item.transcript_id || '—')}</td>
      <td>${escapeHtml(item.protein_id || '—')}</td>
      <td>${escapeHtml(item.hgvsp || '—')}</td>
      <td>${escapeHtml(item.hgvsc || '—')}</td>
      <td>${escapeHtml(item.cdna_range || '—')}</td>
      <td>${escapeHtml(item.cds_range || '—')}</td>
      <td>${escapeHtml(item.protein_range || '—')}</td>
      <td>${item.canonical ? '<span class="badge">Canonical</span>' : '—'}</td>
    </tr>
  `).join('');

  resultRoot.innerHTML = `
    <div class="result-stack">
      <section class="result-card">
        <header>
          <div>
            <p class="kicker">Resolved HGVS</p>
            <h3>${escapeHtml(payload.resolved_candidate)}</h3>
          </div>
          <div class="coord-chip">${escapeHtml(genomic.assembly)} ${escapeHtml(genomic.coordinates || '—')}</div>
        </header>
        <div class="metric-grid">
          <div class="metric"><span>Allele string</span><strong>${escapeHtml(genomic.allele_string || '—')}</strong></div>
          <div class="metric"><span>Chromosome</span><strong>${escapeHtml(genomic.seq_region_name || '—')}</strong></div>
          <div class="metric"><span>Start</span><strong>${escapeHtml(genomic.start || '—')}</strong></div>
          <div class="metric"><span>End</span><strong>${escapeHtml(genomic.end || '—')}</strong></div>
        </div>
        ${alt?.mappings?.length ? `
          <div class="callout">
            <strong>Alternate assembly projection:</strong>
            ${escapeHtml(alt.assembly)} | ${escapeHtml(alt.mappings[0].coordinates || 'No mapping returned.')}
          </div>
        ` : ''}
        <div class="attempt-list">
          ${payload.attempts.map((attempt) => `<span class="attempt-chip">${escapeHtml(attempt.candidate)} | ${escapeHtml(attempt.status)}</span>`).join('')}
        </div>
      </section>

      <section class="result-card table-wrap">
        <header>
          <div>
            <p class="kicker">Transcript consequences</p>
            <h3>cDNA and protein-space matches</h3>
          </div>
        </header>
        <table class="variant-table">
          <thead>
            <tr>
              <th>Transcript</th>
              <th>Protein</th>
              <th>Protein HGVS</th>
              <th>cDNA HGVS</th>
              <th>cDNA</th>
              <th>CDS</th>
              <th>Protein</th>
              <th>Flag</th>
            </tr>
          </thead>
          <tbody>
            ${rows || '<tr><td colspan="8">No transcript-level matches returned.</td></tr>'}
          </tbody>
        </table>
      </section>
    </div>
  `;
  setStatus('Variant ready', 'success');
};

const renderMap = (payload) => {
  const rows = payload.mappings.map((item) => `
    <tr>
      <td>${escapeHtml(item.original_start || '—')} - ${escapeHtml(item.original_end || '—')}</td>
      <td>${escapeHtml(item.coordinates || '—')}</td>
      <td>${escapeHtml(item.strand || '—')}</td>
    </tr>
  `).join('');

  resultRoot.innerHTML = `
    <div class="result-stack">
      <section class="result-card">
        <header>
          <div>
            <p class="kicker">Direct map</p>
            <h3>${escapeHtml(payload.query.identifier)}</h3>
          </div>
          <div class="coord-chip">${escapeHtml(payload.query.build.toUpperCase())}</div>
        </header>
        <div class="metric-grid">
          <div class="metric"><span>Coordinate type</span><strong>${escapeHtml(payload.query.coordinate_type)}</strong></div>
          <div class="metric"><span>Input region</span><strong>${escapeHtml(payload.query.region)}</strong></div>
          <div class="metric"><span>Mappings</span><strong>${escapeHtml(payload.mappings.length)}</strong></div>
          <div class="metric"><span>Species</span><strong>${escapeHtml(payload.query.species)}</strong></div>
        </div>
        ${payload.alternate_build?.mappings?.length ? `
          <div class="callout">
            <strong>${escapeHtml(payload.alternate_build.assembly)}</strong>
            ${escapeHtml(payload.alternate_build.mappings[0].coordinates || 'No alternate-build mapping returned.')}
          </div>
        ` : ''}
      </section>

      <section class="result-card table-wrap">
        <header>
          <div>
            <p class="kicker">Mapping rows</p>
            <h3>Projected genomic coordinates</h3>
          </div>
        </header>
        <table class="mapping-table">
          <thead>
            <tr>
              <th>Original</th>
              <th>Mapped genomic</th>
              <th>Strand</th>
            </tr>
          </thead>
          <tbody>
            ${rows || '<tr><td colspan="3">No mappings returned.</td></tr>'}
          </tbody>
        </table>
      </section>
    </div>
  `;
  setStatus('Mapping ready', 'success');
};

forms.gene.addEventListener('submit', async (event) => {
  event.preventDefault();
  setLoading('Loading gene');
  try {
    const payload = await fetchJson(`/api/gene?${buildQuery(forms.gene)}`);
    renderGene(payload);
  } catch (error) {
    renderError('Gene lookup failed.', error.message);
  }
});

geneCuratedOnlyInput.addEventListener('change', () => {
  if (lastGenePayload) {
    renderGene(lastGenePayload);
  }
});

forms.variant.addEventListener('submit', async (event) => {
  event.preventDefault();
  setLoading('Resolving variant');
  try {
    const payload = await fetchJson(`/api/protein-change?${buildQuery(forms.variant)}`);
    renderVariant(payload);
  } catch (error) {
    renderError('Protein-change resolution failed.', error.message);
  }
});

forms.map.addEventListener('submit', async (event) => {
  event.preventDefault();
  setLoading('Mapping coordinates');
  try {
    const payload = await fetchJson(`/api/map?${buildQuery(forms.map)}`);
    renderMap(payload);
  } catch (error) {
    renderError('Coordinate mapping failed.', error.message);
  }
});

document.querySelectorAll('[data-fill-gene]').forEach((button) => {
  button.addEventListener('click', () => {
    forms.gene.symbol.value = button.dataset.fillGene;
    forms.gene.requestSubmit();
  });
});

document.querySelectorAll('[data-fill-variant]').forEach((button) => {
  button.addEventListener('click', () => {
    const [symbol, proteinChange] = button.dataset.fillVariant.split('|');
    forms.variant.symbol.value = symbol;
    forms.variant.protein_change.value = proteinChange;
    forms.variant.requestSubmit();
  });
});
