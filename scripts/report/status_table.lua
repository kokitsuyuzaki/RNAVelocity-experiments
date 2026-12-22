--[[
pandoc の Lua フィルタ：報告書の付録 A「実施状況一覧」を docs/status.tsv から作る（手で写さないため）。
report.md の ::: {#status-table} ::: の囲みを、次の3つに置き換える。
  1. 実施状況ごとの件数の表（役割〔練習・本番〕ごと）
  2. 全件の一覧表（GEO ID・分類・生物種・役割・実施状況・理由と備考）
  3. 使用範囲か結果の要約が書かれているデータごとの、使用範囲と結果の要約（見出し3と定義リスト）
TSV の場所は report.md のメタデータ status-tsv（リポジトリの最上位からの相対パス。scripts/build_report.sh は最上位で pandoc を動かす）。
列の名前が想定と違うときは止める（status.tsv の形が変わったことに気づくため）。
]]

local COLUMNS = { "geo_id", "category", "species", "role", "scope", "status", "summary", "reason" }
local CATEGORY = {
  ["1"] = "① ヒト・マウス／単純",
  ["2"] = "② ヒト・マウス／複雑",
  ["3"] = "③ その他の生物種／単純",
  ["4"] = "④ その他の生物種／複雑",
}
-- 実施状況の4区分（CLAUDE.md・仕様書の区分）。表の行の順にも使う
local STATUSES = { "解析完了", "実行上の問題で未完了", "情報不足で見送り", "未着手" }
local ROLES = { "練習", "本番" }

local function split(s, sep)
  local out, start = {}, 1
  while true do
    local i = string.find(s, sep, start, true)
    if not i then table.insert(out, string.sub(s, start)); return out end
    table.insert(out, string.sub(s, start, i - 1))
    start = i + #sep
  end
end

local function read_tsv(path)
  local f = io.open(path, "r")
  if not f then error("status.tsv が開けません：" .. path) end
  local text = f:read("a")
  f:close()
  local lines = {}
  for line in string.gmatch(text, "[^\n]+") do
    line = string.gsub(line, "\r$", "")
    if line ~= "" then table.insert(lines, line) end
  end
  local header = split(lines[1], "\t")
  if #header ~= #COLUMNS then error("status.tsv の列の数が想定（" .. #COLUMNS .. "）と違います：" .. #header) end
  for i, name in ipairs(COLUMNS) do
    if header[i] ~= name then error("status.tsv の " .. i .. " 列目が " .. name .. " ではありません：" .. header[i]) end
  end
  local rows = {}
  for n = 2, #lines do
    local cells = split(lines[n], "\t")
    if #cells ~= #COLUMNS then error("status.tsv の " .. n .. " 行目の列の数が " .. #cells .. " です") end
    local row = {}
    for i, name in ipairs(COLUMNS) do row[name] = cells[i] end
    if not CATEGORY[row.category] then error(row.geo_id .. " の category が 1〜4 ではありません：" .. row.category) end
    local known = false
    for _, s in ipairs(STATUSES) do if s == row.status then known = true end end
    if not known then error(row.geo_id .. " の status が4区分のどれでもありません：" .. row.status) end
    table.insert(rows, row)
  end
  return rows
end

-- 文字列をそのまま（Markdown として解釈せずに）セルの中身にする
local function cell(text, emph)
  local inl = pandoc.Inlines(text or "")
  if emph and #inl > 0 then inl = pandoc.Inlines({ pandoc.Emph(inl) }) end
  return { pandoc.Plain(inl) }
end

local function make_table(caption, headers, rows, widths, aligns)
  local simple = pandoc.SimpleTable(pandoc.Inlines(caption), aligns, widths, headers, rows)
  return pandoc.utils.from_simple_table(simple)
end

local function count_table(rows)
  local headers = { cell("実施状況") }
  for _, r in ipairs(ROLES) do table.insert(headers, cell(r)) end
  table.insert(headers, cell("計"))
  local body = {}
  local total_by_role, total = {}, 0
  for _, status in ipairs(STATUSES) do
    local line, sum = { cell(status) }, 0
    for _, role in ipairs(ROLES) do
      local n = 0
      for _, row in ipairs(rows) do
        if row.status == status and row.role == role then n = n + 1 end
      end
      table.insert(line, cell(tostring(n)))
      total_by_role[role] = (total_by_role[role] or 0) + n
      sum = sum + n
    end
    table.insert(line, cell(tostring(sum)))
    total = total + sum
    table.insert(body, line)
  end
  local last = { cell("計") }
  for _, role in ipairs(ROLES) do table.insert(last, cell(tostring(total_by_role[role] or 0))) end
  table.insert(last, cell(tostring(total)))
  table.insert(body, last)
  if total ~= #rows then error("役割が練習・本番のどちらでもない行があります（" .. total .. " / " .. #rows .. "）") end
  local A = pandoc.AlignDefault
  local R = pandoc.AlignRight
  return make_table("表 A-1　実施状況ごとの件数（役割は別表の分類による）",
    headers, body, { 0.40, 0.20, 0.20, 0.20 }, { A, R, R, R })
end

local function list_table(rows)
  local headers = { cell("GEO ID"), cell("分類"), cell("生物種"), cell("役割"), cell("実施状況"), cell("理由・備考") }
  local body = {}
  for _, row in ipairs(rows) do
    table.insert(body, {
      cell(row.geo_id), cell(CATEGORY[row.category]), cell(row.species, true),
      cell(row.role), cell(row.status), cell(row.reason),
    })
  end
  local A = pandoc.AlignDefault
  return make_table("表 A-2　候補データ全件の実施状況（docs/status.tsv の順）",
    headers, body, { 0.11, 0.14, 0.14, 0.06, 0.11, 0.44 }, { A, A, A, A, A, A })
end

local function details(rows)
  local blocks = {}
  for _, row in ipairs(rows) do
    if row.scope ~= "" or row.summary ~= "" then
      local title = pandoc.Inlines(row.geo_id .. "（")
      title:insert(pandoc.Emph(pandoc.Inlines(row.species)))
      title:extend(pandoc.Inlines("、" .. CATEGORY[row.category] .. "、" .. row.role .. "、" .. row.status .. "）"))
      table.insert(blocks, pandoc.Header(3, title, pandoc.Attr("status-" .. row.geo_id, { "unnumbered", "unlisted" })))
      local items = {}
      if row.scope ~= "" then table.insert(items, { pandoc.Inlines("使用範囲"), { cell(row.scope) } }) end
      if row.summary ~= "" then table.insert(items, { pandoc.Inlines("結果の要約"), { cell(row.summary) } }) end
      table.insert(blocks, pandoc.DefinitionList(items))
    end
  end
  return blocks
end

function Pandoc(doc)
  local path = doc.meta["status-tsv"]
  if not path then error("report.md のメタデータに status-tsv がありません") end
  path = pandoc.utils.stringify(path)
  local rows = read_tsv(path)
  local found = false
  doc.blocks = doc.blocks:walk({
    Div = function(div)
      if div.identifier ~= "status-table" then return nil end
      found = true
      local out = pandoc.Blocks({ count_table(rows), list_table(rows) })
      out:insert(pandoc.Para(pandoc.Inlines("使用範囲か結果の要約が書かれているデータの詳細（docs/status.tsv の scope・summary の列）：")))
      out:extend(details(rows))
      return out
    end,
  })
  if not found then error("report.md に ::: {#status-table} ::: の囲みがありません") end
  io.stderr:write(string.format("status_table.lua：%s の %d 件から付録 A を作りました\n", path, #rows))
  return doc
end
