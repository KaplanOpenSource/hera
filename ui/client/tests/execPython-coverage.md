# fetchPython call sites — test coverage

> **Maintainer note:** When adding or modifying calls, update this table.
>
> Startup no longer goes through `/exec`: one `GET /init` brings the project
> list, datatypes, toolkits, the chosen project and the server info. The python
> lives in `ui/server/init_data.py`.
>
> The project calls no longer go through `/exec` either: six named routes under
> `/project/*`, with the python in `ui/server/project_api/`. See
> `plans/ui/client/ENTRYPOINTS_PROJECTS_STEPS.md`.
>
> Every server call now lives in `src/api/`, one class per route group, all on
> the `ApiCall` base class. `src/io/entrypoint.ts` is gone. See
> `plans/API_CLASSES_PLAN.md`.
>
> The document calls went the same way: three named routes under `/document/*`,
> with the python in `ui/server/document_api/`. There is no per-document read:
> `/project/documents` already brings them all, so the store is the only source.
> See `plans/ui/client/ENTRYPOINTS_DOCUMENTS_STEPS.md`.
>
> The repositories went last: four named routes under `/repository/*`, with the
> python in `ui/server/repository_api/`. A repository name is only a nickname for
> a file, so no name crosses the wire: every route takes a path. See
> `plans/ui/client/ENTRYPOINTS_REPOSITORIES_STEPS.md`.

## Named entrypoints (no exec)

Each api class also has its own test file, one test per method:
`serverApi`, `projectApi`, `documentApi`, `repositoryApi`, `nodeApi` and
`workflowApi` `.test.ts`. See `plans/ui/ENTRYPOINT_TESTS_PLAN.md`.

| Entrypoint | Caller | Unit test? | Integration? | Test file |
|---|---|:---:|:---:|---|
| `GET /init` | `ServerApi.init`, `src/io/fetchInit.ts` | yes | no | `serverApi.test.ts`, `fetchInit.test.ts`, `serverReadyGate.test.tsx`, `fetchProjectsAfterInit.test.tsx`, `server/tests/test_init_data.py` |
| `GET /geoshapes` | `ServerApi.geoShapes`, `GeoShapesPreview`, `ViewShapesLayer` (bbox) | yes | no | `fetchGeoShapes.test.ts`, `geoShapesPreview.test.tsx`, `viewShapesLayer.test.tsx`, `server/tests/test_geo_shapes.py` |
| `GET /hgt` | `ServerApi.hgt`, `GeoTiffPreview` (`TiffSource.Hgt`) | yes | no | `serverApi.test.ts`, `geoTiffPreview.test.tsx`, `server/tests/test_hgt_file.py` |
| `GET /cors` | `ServerApi.cors`, `CorsIndicator` | yes | no | `serverApi.test.ts`, `server/tests/test_server.py` |
| `GET /llm/status` | `ServerApi.llmStatus`, `LlmStatusIndicator` | yes | no | `serverApi.test.ts`, `llmStatusIndicator.test.tsx`, `ragStatusLine.test.tsx`, `server/tests/test_llm_download.py`, `server/tests/test_rag_health.py` |
| `POST /llm/chat` (streams JSON lines) | `ServerApi.llmChat`, `ChatPanel` | yes | no | `serverApi.test.ts`, `chatPanel.test.tsx`, `chatProject.test.tsx`, `chatTabsLayout.test.tsx`, `server/tests/test_rag_chat.py`, `server/tests/test_project_summary.py` |
| `GET /llm/chats/{project}` | `ServerApi.llmChats`, `src/io/savedChats.ts` (`useChatLayout`) | yes | no | `chatSave.test.tsx`, `savedChatsOpen.test.tsx`, `server/tests/project_routes/test_llm_chats_routes.py` |
| `GET /llm/chats/{project}/{chat id}` | `ServerApi.llmChatLoad`, `ChatPanel` | yes | no | `savedChatsOpen.test.tsx`, `server/tests/project_routes/test_llm_chats_routes.py` |
| `PUT /llm/chats/{project}/{chat id}` | `ServerApi.llmChatSave`, `src/io/savedChats.ts` (store listener) | yes | no | `chatSave.test.tsx`, `server/tests/project_routes/test_llm_chats_routes.py` |
| `DELETE /llm/chats/{project}/{chat id}` | `ServerApi.llmChatDelete`, `ChatPanel` | yes | no | `chatDelete.test.tsx`, `server/tests/project_routes/test_llm_chats_routes.py` |
| `POST /jupyter/ensure` | `ServerApi.ensureJupyter`, `DetailsViewNotebook` | yes | no | `serverApi.test.ts`, `server/tests/test_jupyter.py` |
| `GET /node-catalog` | `NodeApi.catalog`, `useNodeCatalog` | yes | no | `nodeApi.test.ts`, `useNodeCatalog.test.ts`, `server/tests/test_nodes.py` |
| `POST /node-params/validate` | `NodeApi.validateParams`, `useNodeParamsValidation` | yes | no | `nodeApi.test.ts`, `nodeParamsValidation.test.tsx`, `server/tests/test_node_params.py` |
| `POST /start_workflow` | `WorkflowApi.start`, `RunWorkflowButton` | yes | no | `workflowApi.test.ts`, `runWorkflow.test.tsx`, `server/tests/test_server.py` |
| `GET /workflow_status/{token}` | `WorkflowApi.poll`, `WorkflowRunPoller` | yes | no | `workflowApi.test.ts`, `workflowRunPoller.test.tsx`, `server/tests/test_server.py` |
| `POST /stop_workflow/{token}` | `WorkflowApi.stop`, `RunWorkflowButton` | yes | no | `runWorkflow.test.tsx`, `server/tests/test_workflow_runner.py` |
| `GET /workflow_runs` | `WorkflowApi.runs`, `WorkflowRunSelect` | yes | no | `workflowApi.test.ts`, `workflowRunSelect.test.tsx`, `server/tests/test_workflow_run_history.py` |
| `GET /workflow_run` | `WorkflowApi.run`, `WorkflowRunSelect` | yes | no | `workflowApi.test.ts`, `workflowRunSelect.test.tsx`, `server/tests/test_workflow_run_history.py` |
| `getJson` / `postJson` / `getBytes` / `postBytes` / `postBytesForJson` / `postJsonLines` | `src/api/ApiCall.ts`, `src/api/JsonLinesSplitter.ts` | yes | no | `ApiCall.test.ts`, `apiCallJsonLines.test.ts`, `jsonLinesSplitter.test.ts`, `apiPackageIsolation.test.ts` |
| `GET /project/names` | `fetchProjectsNames` | yes | yes | `FetchProjects.test.ts`, `server/tests/project_routes/test_project_list.py` |
| `GET /project/folders` | `LoadProjectDialog`, `ManageProjectsDialog`, `ProjectCards` | yes | no | `help/welcomeHelp.test.tsx`, `loadProjectChecks.test.tsx`, `manageProjects.test.tsx`, `projectApi.test.ts`, `server/tests/project_routes/test_project_folders.py`, `server/tests/project_routes/test_folder_state.py` |
| `GET /project/documents` | `fetchProjectDetails`, `fetchProjectData` | yes | yes | `FetchProjects.test.ts`, `server/tests/project_routes/test_project_documents.py` |
| `GET /project/toolkits` | `fetchProjectData` | yes | yes | `FetchProjects.test.ts`, `server/tests/project_routes/test_toolkits.py` |
| `GET /project/files` | `ProjectFilesView`, `isFilesFolderEmpty` (`DeleteProjectButton`) | yes | no | `projectApi.test.ts`, `projectFilesView.test.tsx`, `deleteProjectEmptyFolder.test.tsx`, `server/tests/project_routes/test_list_project_files.py` |
| `POST /project/create` | `AddProjectButton` | yes | yes | `addProject.test.tsx`, `integration/addProject.integ.test.tsx`, `server/tests/project_routes/test_create_project.py` |
| `POST /project/delete` | `DeleteProjectButton`, `DeleteProjectsButton` (`ManageProjectsDialog`) | yes | yes | `deleteProject.test.tsx`, `manageProjectsDelete.test.tsx`, `manageProjectsDeleteStates.test.tsx`, `integration/deleteProject.integ.test.tsx`, `server/tests/project_routes/test_delete_project.py` |
| `POST /project/export` | `ExportProjectButton`, `exportProjectsToZip` (`ExportProjectsButton`, `DeleteProjectsButton`) | yes | no | `exportProject.test.tsx`, `manageProjectsExport.test.tsx`, `manageProjectsDelete.test.tsx`, `projectApi.test.ts`, `server/tests/project_routes/test_export_project.py` |
| `POST /project/load` | `LoadProjectDialog` | yes | no | `loadProject.test.tsx`, `projectApi.test.ts`, `ApiCall.test.ts`, `server/tests/project_routes/test_load_project.py` |
| `POST /project/detectNotebooks` | `detectNotebooks` (on folder change and the Actions button) | yes | no | `detectNotebooks.test.tsx`, `server/tests/project_routes/test_detect_notebooks.py` |
| `POST /document/create` | `AddDocumentButton`, `duplicateDocuments` | yes | yes | `addDocument.test.tsx`, `documentOperations.test.ts`, `treeInteractions.test.tsx`, `integration/documents.integ.test.tsx`, `server/tests/test_documents.py` |
| `POST /document/update` | `useShownDoc` | yes | yes | `documentOperations.test.ts`, `saveDocument.test.tsx`, `TwoUiSync.test.tsx`, `integration/documents.integ.test.tsx`, `server/tests/test_documents.py` |
| `POST /document/delete` | `deleteDocuments`, `DeleteDocumentButton`, `DeleteSelectedButton` | yes | yes | `deleteDocumentButton.test.tsx`, `documentOperations.test.ts`, `projectActions.test.tsx`, `treeInteractions.test.tsx`, `integration/documents.integ.test.tsx`, `server/tests/test_documents.py` |
| `GET /repository/registered` | `useRegisteredRepositories` | yes | no | `registeredRepositories.test.tsx`, `server/tests/test_repositories.py` |
| `GET /repository/get` | `DetailsViewRepo` | yes | yes | `detailsViewRepo.test.tsx`, `integration/centralRepo.integ.test.tsx`, `server/tests/test_repositories.py` |
| `GET /repository/jsonsInFolder` | `CentralRepoFolder`, `DetailsViewMergedRepo` | yes | yes | `centralRepoFolder.test.tsx`, `detailsViewRepo.test.tsx`, `integration/centralRepo.integ.test.tsx`, `server/tests/test_repositories.py` |
| `POST /repository/loadIntoProject` | `RepoTreeAddButton`, `UpdateRepositoriesButton`, `loadRepositoryIntoProject` | yes | no | `repoTreeAddButton.test.tsx`, `updateRepositoriesButton.test.tsx`, `repoTreeInteractions.test.tsx`, `server/tests/test_repositories.py` |

A load answers `added` and `problems` as well as the project: hera skips what it
cannot load without raising, so the route counts the documents before and after
and reports the reason. See `plans/ui/client/ENTRYPOINTS_REPOSITORIES_STEPS.md`.

## Gaps

- No integration test for loading a repository into a project (`POST
  /repository/loadIntoProject`), or for the repository views in the browser.
- No integration test for exporting a project (`POST /project/export`).
- No integration test for loading a project (`POST /project/load`).
- No integration test for the project folders list (`GET /project/folders`).
