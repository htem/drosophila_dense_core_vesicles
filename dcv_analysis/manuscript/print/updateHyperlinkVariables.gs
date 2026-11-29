/**
 * updateHyperlinkVariables.gs  --  DCV paper: sync manuscript numbers from the Sheet into the Doc.
 *
 * Same mechanism as BANC-project. Every number in the Google Doc is a HYPERLINK whose URL is
 *   var/<variable_name>            (e.g. link text "137,992", link URL "var/fafb_neurons_total")
 * This script reads the variable Sheet (produced by R/text/numbers.R -> numbers.csv -> write_sheet)
 * and replaces the visible text of each var/ link with the current sheet value. Resolved numbers are
 * coloured blue (#1155CC); links whose identity is missing from the sheet are flagged red (#CC0000).
 *
 * Setup:
 *   1. Extensions -> Apps Script in the manuscript Doc; paste this file.
 *   2. Set VARIABLES_SHEET_ID below to the 'variables' Sheet id (== keys.csv gsheet_dcv_variables_id).
 *      NB it is dcv_variables, NOT connectome_agents_variables -- pointing it at the wrong sheet
 *      turns the whole document red and looks exactly like a broken script.
 *   3. Run updateHyperlinkVariables (authorise on first run).
 * The sheet's first two columns must be variable_name (A) then value (B) -- the order numbers.R writes.
 *
 * Every run logs a per-link report to the execution log (View -> Execution log). Read it before
 * concluding anything: getUi().alert() does NOT render when the function is run from the Apps
 * Script editor, so the log is the only reliable feedback channel.
 */

const VARIABLES_SHEET_ID = 'REPLACE_WITH_DRIVE_ID';   // the 'variables' Sheet id (dcv_variables)
const VARIABLES_TAB      = 'variables';
const COLOUR_RESOLVED    = '#1155CC';                  // Docs hyperlink blue
const COLOUR_UNRESOLVED  = '#CC0000';                  // unknown identity -> red

// Deliberately tolerant. Docs rewrites what you type into the link box: it adds a scheme, and it
// often appends a trailing slash. A strict /^var\/(\w+)$/ silently ignores every one of those,
// which presents as "the script does nothing" rather than as an error.
const VAR_URL_RE   = /^(?:https?:\/\/)?(?:www\.)?var\/([A-Za-z0-9_]+)\/?$/;
// Anything mentioning "var" that the matcher still rejects is worth shouting about.
const VAR_ISH_RE   = /(^|\/|\.)var\//i;

function updateHyperlinkVariables() {
  const lookup = readLookup_();
  const doc = DocumentApp.getActiveDocument();
  const containers = [doc.getBody(), doc.getHeader(), doc.getFooter()].filter(Boolean);
  const fns = doc.getFootnotes();
  for (let i = 0; i < fns.length; i++) containers.push(fns[i].getFootnoteContents());

  let resolved = 0, unresolved = 0, unchanged = 0;
  const missing = [], malformed = [];
  containers.forEach(function (c) {
    const r = processContainer_(c, lookup, missing, malformed);
    resolved += r.resolved; unresolved += r.unresolved; unchanged += r.unchanged;
  });

  const summary = resolved + ' resolved (blue), ' + unresolved +
                  ' unresolved (red), ' + unchanged + ' already up to date.';
  Logger.log(summary);
  Logger.log('sheet variables loaded: ' + Object.keys(lookup).length);

  if (malformed.length) {
    Logger.log('--- ' + malformed.length + ' link(s) look like var/ links but do NOT parse. ' +
               'Fix the URL in the Doc: ---');
    dedupe_(malformed).forEach(function (s) { Logger.log('    ' + s); });
  }
  if (missing.length) {
    Logger.log('--- ' + dedupe_(missing).length + ' identity(ies) parsed fine but are ABSENT ' +
               'from the sheet. Add them to numbers.R / the sheet: ---');
    dedupe_(missing).forEach(function (s) { Logger.log('    ' + s); });
  }

  try { DocumentApp.getUi().alert('Variables updated:\n' + summary); } catch (e) {}
}

function dedupe_(arr) {
  const seen = {}, out = [];
  arr.forEach(function (s) { if (!seen[s]) { seen[s] = true; out.push(s); } });
  return out.sort();
}

function readLookup_() {
  const ss = SpreadsheetApp.openById(VARIABLES_SHEET_ID);
  const sh = ss.getSheetByName(VARIABLES_TAB) || ss.getSheets()[0];
  const last = sh.getLastRow();
  const map = {};
  if (last < 2) return map;
  const rows = sh.getRange(2, 1, last - 1, 2).getValues();   // A = variable_name, B = value
  rows.forEach(function (row) {
    const id = String(row[0]).trim();
    if (id) map[id] = (row[1] === '' || row[1] === null) ? null : String(row[1]);
  });
  return map;
}

function processContainer_(container, lookup, missing, malformed) {
  let resolved = 0, unresolved = 0, unchanged = 0;
  let search = container.findElement(DocumentApp.ElementType.TEXT);
  while (search) {
    const el = search.getElement().asText();
    const txt = el.getText();
    // Group maximal runs of characters that share one link URL.
    //
    // THIS USED TO CALL getLinkUrl(i) FOR EVERY CHARACTER, and on 2026-09-18 that made the
    // whole function die with "Exceeded maximum execution time" -- six minutes, nothing
    // written, after a log line saying "21 resolved" that made it look like it had worked.
    // (The summary is logged from counters; the document mutations are flushed at the end,
    // so a timeout loses them. Read the ARTEFACT, not the log: the Doc's modifiedTime had
    // not moved.) The document had just grown by the 22-legend block, which was enough to
    // cross the cap -- one API call per character over ~180,000 characters.
    //
    // getTextAttributeIndices() returns only the offsets where SOME attribute changes, which
    // is a few dozen per paragraph rather than thousands, so getLinkUrl is called once per
    // segment. Segments split on attributes we do not care about (a colour or bold boundary
    // inside one link), so adjacent segments carrying the same URL are MERGED -- without
    // that, a link split by a colour boundary would be rewritten twice and corrupt the text.
    const runs = [];
    const bounds = el.getTextAttributeIndices().slice();
    if (bounds.length === 0 || bounds[0] !== 0) bounds.unshift(0);
    bounds.push(txt.length);
    for (let b = 0; b < bounds.length - 1; b++) {
      const s = bounds[b], e = bounds[b + 1] - 1;
      if (e < s) continue;
      const u = el.getLinkUrl(s);
      if (!u) continue;
      const last = runs.length ? runs[runs.length - 1] : null;
      if (last && last.url === u && last.end === s - 1) last.end = e;
      else runs.push({ start: s, end: e, url: u });
    }
    // apply right-to-left so offsets stay valid
    for (let k = runs.length - 1; k >= 0; k--) {
      const rawUrl = String(runs[k].url || '').trim();
      const m = VAR_URL_RE.exec(rawUrl);
      if (!m) {
        if (VAR_ISH_RE.test(rawUrl)) {
          malformed.push(JSON.stringify(txt.substring(runs[k].start, runs[k].end + 1)) +
                         '  ->  ' + rawUrl);
        }
        continue;
      }
      const id = m[1], s = runs[k].start, e = runs[k].end;
      if (Object.prototype.hasOwnProperty.call(lookup, id) && lookup[id] !== null) {
        const val = lookup[id];
        if (el.getText().substring(s, e + 1) === val) {
          el.setForegroundColor(s, e, COLOUR_RESOLVED); unchanged++;
        } else {
          el.deleteText(s, e);
          el.insertText(s, val);
          el.setLinkUrl(s, s + val.length - 1, runs[k].url);
          el.setForegroundColor(s, s + val.length - 1, COLOUR_RESOLVED);
          resolved++;
        }
      } else {
        missing.push(id + '   (link text: ' +
                     JSON.stringify(txt.substring(s, e + 1)) + ')');
        el.setForegroundColor(s, e, COLOUR_UNRESOLVED); unresolved++;
      }
    }
    search = container.findElement(DocumentApp.ElementType.TEXT, search);
  }
  return { resolved: resolved, unresolved: unresolved, unchanged: unchanged };
}

/**
 * Read-only diagnostic. Logs every hyperlink run in the Doc whose URL looks like a var/ link,
 * plus any link URL that is not an ordinary http(s) reference, and says whether each one parses.
 * updateHyperlinkVariables now reports the same thing inline, so reach for this only when you
 * want the full inventory including links that resolved.
 */
function diagnoseVariableLinks() {
  const lookup = readLookup_();
  const doc = DocumentApp.getActiveDocument();
  const containers = [doc.getBody(), doc.getHeader(), doc.getFooter()].filter(Boolean);
  const fns = doc.getFootnotes();
  for (let i = 0; i < fns.length; i++) containers.push(fns[i].getFootnoteContents());

  let totalRuns = 0;
  const interesting = [];
  containers.forEach(function (c) {
    let search = c.findElement(DocumentApp.ElementType.TEXT);
    while (search) {
      const el = search.getElement().asText();
      const txt = el.getText();
      // Same attribute-index walk as processContainer_, and for the same reason: a
      // per-character getLinkUrl() scan times this function out on the current document.
      // Kept in the SAME shape as the loop it replaces (start / i / curUrl) so the body
      // below did not have to be touched.
      const marks = el.getTextAttributeIndices().slice();
      if (marks.length === 0 || marks[0] !== 0) marks.unshift(0);
      marks.push(txt.length);
      let start = 0, curUrl = txt.length ? el.getLinkUrl(0) : null;
      for (let b = 1; b < marks.length; b++) {
        const i = marks[b];
        const u = (i < txt.length) ? el.getLinkUrl(i) : null;
        if (u !== curUrl || i === txt.length) {
          if (curUrl) {
            totalRuns++;
            const raw = String(curUrl).trim();
            if (VAR_ISH_RE.test(raw) || !/^https?:\/\//i.test(raw)) {
              const m = VAR_URL_RE.exec(raw);
              const verdict = !m ? '[does NOT parse]'
                            : (Object.prototype.hasOwnProperty.call(lookup, m[1]) &&
                               lookup[m[1]] !== null) ? '[ok -> ' + lookup[m[1]] + ']'
                                                      : '[parses, but not in sheet]';
              interesting.push(JSON.stringify(txt.substring(start, i)) +
                               '  ->  ' + raw + '   ' + verdict);
            }
          }
          start = i; curUrl = u;
        }
      }
      search = c.findElement(DocumentApp.ElementType.TEXT, search);
    }
  });

  Logger.log('sheet variables loaded: ' + Object.keys(lookup).length);
  Logger.log('total hyperlink runs in doc: ' + totalRuns);
  Logger.log('candidate variable links: ' + interesting.length);
  dedupe_(interesting).forEach(function (s) { Logger.log(s); });
}
